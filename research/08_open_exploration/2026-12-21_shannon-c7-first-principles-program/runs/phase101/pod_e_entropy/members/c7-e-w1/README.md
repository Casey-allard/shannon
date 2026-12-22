# Phase101 / Pod E / worker c7-e-w1 (p101-w1) — rigorous BnB for max_{ℓ∈W*} P_B(ℓ(y)=±1), D_B-specific

**Scope:** only `runs/phase101/pod_e_entropy/members/c7-e-w1/`. Recurrence-only; **no Θ(C₇) or rate improvement claim**; corridor unchanged.
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
C++ only for BnB (`scripts/bnb_bad.cpp`, compiled to `/tmp/bnb_bad_w1`, ELF removed from member dir).

## Bottom line

For B∈{n21,n24new,n30new}: W=span_F7(D_B) (dim d=13/14/19), pair masses q_i=2u^{w_i}/Z_B, zero row 1/Z_B,
`p_+(ℓ)=Pr_{y∈D_B}(ℓ(y)=±1)=Σ_{pairs: ℓ(y)∈{±1}} q_i`, ℓ∈W* (t∈F7^d up to ℓ→−ℓ).

1. **RIGOROUS PROOF for B=n21:** `max_{ℓ∈W*} p_+(ℓ) ≤ 0.52604748427 < p* = 0.5260475418008435153…`.
   Complete exhaustive branch-and-bound over all t∈F7^13 (up to t→−t; first nonzero t∈{1,2,3}) in a low-weight flag basis:
   11,951,440 nodes, 10,244,089 pruned, 0 leaves, 0 counterexamples, complete=true, 38.1 s.
   Every branch is pruned with accumulated bad mass `bad = Σ_{ℓ(y)∉{±1}} q_i` ≥ 0.34627434183638106, versus exact threshold
   `theta21=1−1/Z21−p*=0.34627428430536111999…`; minimum slack `5.753×10^-8` ≫ double rounding error (~1e-13).
   Hence `p_+ ≤ 1−1/Z21−0.346274341836 = 0.52604748427 = p* − 5.75e-8`.
   This is a full proof over all linear functionals on W for B=n21 (D_B-specific, Hamming weight u^{wt}).
2. **B=n24new, n30new: no counterexample found; full BnB NOT completed.**
   - Best discovered functionals: n24new `p_+=0.4984566348240828` at ambient `a=e_0+e_13` (margin −0.0275909);
     n30new `p_+=0.5101904411334427` at ambient `a=e_22` (margin −0.0158571). Both far below p*.
   - Exhaustive over **all ambient functionals supported on ≤3 coordinates** (FFT Radon with full Fourier sum incl. r=0, verified by direct evaluation):
     maxima exactly the above three values (n21/n24/n30). Exhaustive over all pivot-basis-supported ≤4-coordinate functionals gives
     n21 0.496853494590834, n24new 0.498456634824087, n30new 0.499283421489538. These are exact slices, not all ℓ.
   - Partial exhaustive BnB: n24new 3,145,728 nodes / 31.8 s (pruned 2,696,331, leaves 0, not complete); n30new 300,000 nodes / 26.0 s
     (pruned 257,131, leaves 0, not complete). No leaf violates p_+, but these are not proofs.
3. **No counterexample p_+>p*** for any B; therefore no new rank1 p-raise/rate candidate is triggered. Exact distributions and in-span gains
   for the best-found ℓ per B are recorded below and in `outputs/05_final_search.json`.
4. **Correction from w5 accepted:** the first version of `scripts/02_search.py` omitted the r=0 Fourier term `(2/7)q_sum`. It is fixed in
   `scripts/02_search.py`, values corrected in `outputs/02_search_corrected.json` (argmax t unchanged), and the final `05_final_search.py`
   includes the r=0 term and checks FFT against direct evaluation.

## Normalization / exact data
`Z_B = 1 + 2Σ_{pairs} u^{w_i}` (zero row + both signs), `u=1/(2cos(π/7))=0.5549581320873711914…`, `q_sum=Σ_i q_i=1−1/Z_B`.
D_B pair lists and weights reused from Phase100 w2 `outputs/dfs_input_{n21,n24new,n30new}.txt` (canonical ± pairs in W pivot coordinates,
N=3860/11377/177771; identical D/Z to Phase100 w1). Ambient map y=z@L built in `scripts/03_ambient.py` and verified to take values only in
{0,±1} (same support as signed-kernel rows).

- n21: Z=7.8321922181610704917…, q_sum=0.8723218261062046353…, theta21=0.34627428430536111999…
- n24new: Z=10.5094734419566001830…, q_sum=0.9048477542169015559…, theta24=0.37880021241605804064…
- n30new: Z=18.9223990204113230301…, q_sum=0.9471525783320965695…, theta30=0.42110503653125305419…

## Exact residue distributions (70+ digit Decimal) and outer gains

For best ℓ (ambient a): `p_c=Pr(ℓ(y)=c)`, `p±1=p1+p6`, `p±2=p2+p5`, `p±3=p3+p4`;
`G_A(ℓ)=δ_A p±1 − loss2_A p±2 − loss3_A p±3` with brief's δ/loss constants for A∈{n21,n12}.

- **n21**, a=e10 (ℓ(y)=y10): p0=0.50314650540916640016…, p1=0.21187192704038198635…, p6=0.28498156755045161349…,
  p±1=0.49685349459083359984…, p±2=p±3=0.
  G21=+0.00029579490118985927…, G12=+0.00176477157008452464… (this is the known baseline coordinate; p_+<p*).
- **n24new**, a=e0+e13: p0=0.43825681997496279122…, p1=0.28607392811518773285…, p6=0.21238270670889506497…,
  p±1=0.49845663482408279782…, p±2=0.06328654520095441096… (all at residue +2; p5=0), p±3=0.
  G21=−0.00469987185808819536…, G12=−0.00427513536190697297….
- **n30new**, a=e22: p0=0.48980955886655726916…, p1=0.26239184398889338204…, p6=0.24779859714454934879…,
  p±1=0.51019044113344273084…, p±2=p±3=0.
  G21=+0.00030373486906307363…, G12=+0.00181214300723123625….

All best p_+ are strictly below p*: differences −0.02919404721 (n21), −0.02759090698 (n24new), −0.01585710067 (n30new).
No p_+>p*, so no fixed-point p update, no new F2 candidate, no rank/rate change.

## Branch-and-bound method (D_B-specific, rigorous for n21)
- Parameterize ℓ on W by t∈F7^d in an ordered basis b1..bd of W chosen greedily from lowest-weight D_B rows (`04_profile`, `06_export_bnb`).
  For each canonical pair rep y_i=z_i, express z_i=Σ_j λ_{ij}b_j over F7; ℓ(y_i)=λ_i·t.
  Pair i becomes determined at depth `depth_i=max{j: λ_ij≠0}+1`.
- Objective: `p_+ = q_sum − bad(t)` where `bad(t)=Σ_{i: (λ_i·t) mod 7 ∉ {1,6}} q_i`. Need prove `bad(t) ≥ theta=1−1/Z−p*`
  for all t (θ=0.34627428430536111999… for n21). DFS fixes t_0..t_{d−1}; at depth k add q_i for all pairs with depth_i=k whose
  residue is not ±1. Prune when accumulated bad ≥ theta. t→−t symmetry: first nonzero coordinate restricted to {1,2,3}.
- Soundness: every pair is eventually determined; zero row contributes residue 0 and is already accounted by q_sum=1−1/Z.
  For n21 the search **completed** (complete=true, leaves=0, badleaf=0); the minimum pruned accumulated bad mass is 0.34627434183638106,
  exceeding the exact threshold 0.34627428430536112 by 5.75e-8. Floating error is bounded far below 1e-12 (double q computed from u to
  24 digits and Z to ~38 digits; ≤3860 additions; rounding of theta ≤1e-16), so the inequality is certified.
- n24new/n30new runs are partial (capped by time/nodes); outputs record nodes, pruned counts, min pruned bad mass, complete=false.

## Files
- `scripts/01_prep.py` → `outputs/01_prep.json`, `pairs_*.npz`: pair reps z, weights, q_i, Z, coordinate p_+.
- `scripts/02_search.py` (FFT slice search; fixed) → `outputs/02_search.json` (original, pre-fix), `outputs/02_search_corrected.json`.
- `scripts/03_ambient.py` → `outputs/03_L.json`, `ambient_*.npz`: ambient lift L and y=z@L.
- `scripts/04_profile.py` → `outputs/04_profile.json`: low-weight flag determined-mass profiles.
- `scripts/05_final_search.py` → `outputs/05_final_search.json`, `outputs/05_final_search.log`: corrected ambient support≤3 + hill search,
  exact Decimal residue distributions, gains G21/G12.
- `scripts/06_export_bnb.py` → `outputs/bib_*.txt`, `bib_*_meta.json`: λ tables for BnB.
- `scripts/bnb_bad.cpp` → `outputs/06_bnb_n21.json` (rigorous complete run), `outputs/06_bnb_n{24new,30new}_partial.json` (partial).
- `submission.json`, `submission.md`, this `README.md`.

## Caveats
- Rigorous universal upper bound established **only for B=n21**. For n24new/n30new only +3-ambient-support/≤4-pivot-support exhaustive slices,
  hill-climb and partial BnB are available; all evidence points to maxima ~0.4985/0.5102 < p*, but no full proof for these two B.
- No claim uses Lee-metric/sphere-subspace Fourier bounds (not applicable to D_B signed-ternary support with Hamming u^{wt}); all code uses
  D_B rows directly. Recurrence-only; not a Theta claim.
