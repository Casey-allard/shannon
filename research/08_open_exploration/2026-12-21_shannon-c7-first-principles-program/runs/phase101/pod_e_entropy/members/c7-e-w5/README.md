# c7-e-w5 — Phase101 independent PTC audit (p101-w5)

## Verdict: **FAIL / INCOMPLETE** on the Phase101 core p_+ target at finalize snapshot.

**No D_B-specific proof of `p_+(ℓ) ≤ p*` and no counterexample `p_+(ℓ) > p*` was delivered by w1/w2/w3 at the time of finalization.** Only heuristic searches and one irrelevant full-subspace theorem exist. The base D_B data, exact Z, coordinate distributions, and threshold/gain constants are independently verified. Recurrence-only, not Θ(C7); corridor unchanged; no rate improvement.

`p* = 0.526047541800843515323827385989659804076866996857...`

## What was audited

### 1. Base D_B measure (independent from Phase100 w1 D arrays) — PASS
Canonical evaluator: `W=span_F7(D_B)`; pivot chart `pivW`; any functional on W is fixed by `t∈F7^d` and `ℓ(y)=Σ t_j y[piv_j] mod7`. `D_B` contains zero + both signs of each pair; `Z=Σ_{y∈D_B}u^{wt(y)}=1+Σ_pairs 2u^w = 1+2Σpairs u^w`.

| B | dim W | \|D_B\| | pairs | Z (independent Decimal) | best coordinate p_+ | argmax pivot |
|---|---|---|---|---|---|---|
| n21 | 13 | 7721 | 3860 | 7.83219221816107049173674727921210151187… | 0.49685349459083358648… | 10 |
| n24new | 14 | 22755 | 11377 | 10.5094734419566001830… | 0.49685349459083358648… (our pivot chart) | 11 |
| n30new | 19 | 355543 | 177771 | 18.9223990204113230301… | 0.4968534945902757… | 16 |

Matches w1 `01_prep.json` (Z rel err <1e-15, coord p_+ match <1e-12), w2 `01_prepare.json` (Z matches to 60+ decimals, d/D/pairs exact). The exact coordinate p_+ values are below p*.

### 2. w1 `02_search.py` / `02_search.json` — **normalization defect confirmed**; heuristic only; no proof
`enumerate_support` FFT computes `Σ_{pairs} q_i g(ℓ(v_i))` with `g=1_{±1}` but omits the `r=0` Fourier term `ghat[0]·F[0]/7 = (2/7)·qsum = (2/7)(1−1/Z)`. Logged k-support values are therefore `p_+ − (2/7)qsum`, NOT `p_+`; the argmax t per k is unchanged (constant shift for fixed qsum), and direct hillclimb values are correct. Missing constants:

| B | missing `(2/7)(1−1/Z)` |
|---|---|
| n21 | 0.249234807459… |
| n24new | 0.258527929777… |
| n30new | 0.270615022381… |

Corrected support candidates from the logged t (verified by direct exact distribution):
- n21 `t=e_10`: reported 0.247618687132 → actual **0.49685349459083358648…** (equals coord max); `G21=+0.000295794901189859…`, `G12=+0.001764771570084525…`, p2=p3=0.
- n24new `t=(1,0,…,0,1 at pos11,0,0)`: reported 0.239928705048 → actual **0.49845663482408279049…**; p2=0.06328654520…, p3=0; `G21=−0.004699871858088284…`, `G12=−0.004275135361906952…`.
- n30new `t` with positions 5 and 16 =1 (S=[2,4,5,16],a=[0,0,1,1]): reported 0.228668399109 → actual **0.49928342148945988092…**; `G21=−0.007276284436086818…`, `G12=−0.007390093372391207…`.

All are far below `p*=.5260475418008435`. w1 also reports hill best (direct, correct objective): n21 0.4968534945908338, n24new 0.485010402533337, n30new 0.4658787576784684. w1 delivered only `outputs/01_prep.json, 02_search.{json,log}, pairs_*.npz, ambient_*.npz` and `scripts/01–03`; **no README, no submission, no BnB/ILP proof, no counterexample**. Our message to p101-w1 flagged the FFT defect.

### 3. w2 heuristic search candidates — exactly verified; all < p*; no proof
`01_prepare.json` is consistent. `03_export.py` exports greedy-basis coordinates; we reconstructed the greedy→pivot functional transform from w2's own Phase100 D arrays and verified every `search_*.json` t exactly on our canonical D_B (diff p_+ ≤1.9e-13, diff G ≤1.3e-15):

| file | pp (exact) | p2 | p3 | G21 | G12 | <p*? |
|---|---|---|---|---|---|---|
| search_n21_m0/m1/m2 | 0.4968534945908336 | 0 | 0 | +0.0002957949011899 | +0.0017647715700845 | yes |
| search_n24new_m0 | 0.4984566348240828 | 0.063286545201 | 0 | −0.0046998718580883 | −0.0042751353619070 | yes |
| search_n24new_m1/m2 | 0.4968534945908336 | 0 | 0 | +0.0002957949011899 | +0.0017647715700845 | yes |
| search_n30new_m0 | 0.4803266476521540 | 0.078425050265 | 0 | −0.0059058857753093 | −0.0057856736844054 | yes |
| search_n30new_m1/m2 | 0.4546870897079139 | 0 | 0 | +0.0002706917114133 | +0.0016150009166428 | yes |

w2's G21/G12 use the brief's float constants; exact formulas agree. w2 delivered only `01_prepare.json`, greedy/pairs/zall npz, `inst_*.txt`, `search_bin`, `search_*.json/.log`, and scripts 01–03; **no README, no submission, no rigorous BnB/ILP output at snapshot** (only compiled `outputs/search_bin`, which is a heuristic ascent/ILS binary per `search.cpp`, not a proof).

### 4. w3 `01_fourier_certificate.json` — **FAIL_SCOPE, cannot be cited for D_B**
The theorem proved is: for **every F7-linear subspace W and its full-subspace weight measure** `Z=Σ_{y∈W}u^{wt(y)}` over all `7^{dim W}` vectors, `P1(L)<p*` with `P1=p_1+p_{−1}`. It uses `F(a)=7^{-(n-dimW)}Σ_{v∈W⊥}∏φ_{a_i+v_i}>0` and `f3=F(3a)/Z>0`.

The Phase101 domain is **not** that measure: `D_B={y∈F7^n: y has signed-ternary entries, kernel factor rows}` with `|D_B|=7721/22755/355543` vs `|W|=7^13/7^14/7^19`; `P_B(y)=u^{wt(y)}/Z_B` over `D_B`, `Z_B=1+2Σpairs u^w`. D_B is a sparse negation-closed subset, not all of W. Therefore the Fourier theorem establishes nothing about `P_B(ℓ(y)=±1)` on D_B. **No D_B-specific certificate/proof or counterexample was supplied by w3 at snapshot** (`outputs/01_fourier_certificate.json` only; no README/submission). Flagged per lead scope check.

### 5. Exact thresholds/gains constants (audited earlier phases, used here) — PASS
- `p*=0.526047541800843515323827385989659804076866996857…`.
- For outer A=n21: `δ21=0.00059533625990383919424988673576695596624062731074385044533918971000410328649933…`, `L2_21=0.07895234525637141183531201398021402208971064990424461719356362820993839600049685…`, `L3_21=0.12407636167605773744221341326883832338631585832736321012794753005076216952824300…`.
- For outer A=n12: `δ12=0.00355189525543709990294713586165002642998635918378867096255332493522366715933826876151…`, `L2_12=0.09552743160466567079466809048295166641777262571074492112988567785208767547678270276053…`, `L3_12=0.12033793581884789447434953495346320523069057048116736371547376091732331888120978016019…`.
- Gain `G_A(ℓ)=δ_A p_+ − L2_A p_2 − L3_A p_3`; target p_+>p* (equivalently beat baseline rate); positive G alone is not improvement since baseline p*=.5260475.

### 6. w5 independent search (negative evidence only)
Canonical pairs built independently from Phase100 w1 D arrays; coordinate-ascent with random restarts, seeds 1010501–1010503 (`01_independent_search.py`): n21 hill best 0.48538875 (<coord 0.49685349), n24new hill best 0.4984566348240829 (matches w1 corrected/w2 max), n30new hill best 0.45385109 (<w1 corrected 0.49928342). All <p*. 200 starts for n21/n24, 14 for n30new; heuristic, not proof.

## Deliverables / files
- `README.md`, `submission.json`, `submission.md`
- `scripts/audit_lib.py` — canonical D_B evaluator, exact Decimal distribution, exact gain constants.
- `scripts/01_independent_search.py` + `outputs/01_search.log`, `outputs/01_independent_search.json` — independent hillclimb.
- `scripts/02_audit.py` + `outputs/02_audit.json`, `outputs/02_audit.log` — w1/w2/w3 output audit, w1 FFT defect, w3 scope mismatch, corrected candidates.
- `scripts/03_verify_w2_candidates.py` + `outputs/03_w2_candidates.json`, `outputs/03_w2_candidates.log` — exact verification of every w2 candidate (via greedy→pivot transform).
- `outputs/final_summary.json` — machine-readable verdict/evidence.

## Caveats
- Snapshot at finalize: w1/w2/w3 had only partial artifacts and no README/submission/final proof. w1/w2 searches are heuristic, not exhaustive and not proofs. w3 theorem is wrong measure and cannot be cited. No p_+>p* candidate and no D_B-specific p_+≤p* certificate were found.
- Recurrence-only, not Theta(C7); corridor unchanged; EOH out of scope.
