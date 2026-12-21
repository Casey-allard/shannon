# Submission — c7-s-w4 (Pod S, beyond-closed multiplicative parameters)

**Tree/task context:** tree-6be26c8968d658d3, task-49 (Pod E brief references); worker c7-s-w4 under Pod S lead c7-pod-s. (No separate task ID was supplied to this worker; report to lead with the worker name and pod directory.)

## Result in one paragraph

This track tested genuinely non-conic/non-rank-family multiplicative candidates. Every
unconditional candidate either collapsed exactly to a closed rank family or failed the
product law by an exact witness. The three sharp results are:
(1) free-skew-field fitting rank `H_nc^F` equals ordinary Haemers minrank `H^F` exactly
(proof via generic scalar specialization); its fractional/blow-up version equals
fractional Haemers, hence 4 and 7/2 on C7 (dead). (2) Every unitarily invariant
Kronecker-multiplicative matrix-norm fitting bound has graph-independent value
`||I_n||>=n`; absolute/Frobenius/`l_inf->l_2`/`l_2->l_1` fits give exactly n; the
classical growth operator norms `l_inf->l_1`, `l_2->l_1`, `l_inf->l_2` fail
multiplicativity with exact integer matrices. (3) PSD sign-rank / box
`Phi_Box(G)=1+r_+(G)` has exact values `C5=3`, `C7=3`, exact integer rank-10 Gram
certificate proving `Phi_Box(C7^2)<=11` (and `>=alpha(C7^2)=10`), so the finite-level
n=2 root is in `[sqrt(10),sqrt(11)] = [3.16228,3.31662] < theta(C7)`, but
`Phi_Box(C7^2)>=10 > 9 = Phi_Box(C7)^2` proves exact nonmultiplicativity; numerically
`r_+(G27)=8` so `Phi_Box(G27)~9 > 7`, failing G27 calibration.

## Best-defined object

**Free-skew-field fitting rank `H_nc^F(G)`** (exact theorem): domain finite graphs; field
`F`; feasible matrices in `M_n(F<x_1,...,x_m>)` with nonzero diagonal and zero
off-diagonal entries on non-edges; value inner/Cohn rank over the free skew field.
Laws proved: validity `alpha(G)<=H_nc^F(G)`; submultiplicativity; exact identity
`H_nc^F=H^F`; fractional collapse to `H_f^F`. Calibration: `C5=3`, `C7=4`, `G27<=7`,
`H_f(C5)=5/2`, `H_f(C7)=7/2`.

**Best live conditional object (not a spectral point):** CB
`1+r_+(C7^{boxtimes 2k})<=11^k` for all k≥1 implies
`Theta(C7)<=sqrt(11)=3.3166247903554 < theta(C7)=3.3176672073940954`.

## Laws proved / assumed per candidate

| candidate | validity | monotonicity | multiplicativity | evaluation |
|---|---|---|---|---|
| `H_nc^F` | proved | inherited/not needed | proved via `=H^F` | C5=3, C7=4; frac 5/2, 7/2 |
| unitarily invariant norm fit | proved via compression | not needed | proved when norm Kronecker-mult. | constant `||I_n||>=n`: C5>=5, C7>=7, G27>=27 |
| `l_inf->l_2`, `l_2->l_1` fit | proved | not needed | FALSE (exact 11,11->129) | value n from moment bound (C5=5,C7=7) |
| `Phi_Box=1+r_+` | proved (Stage-27 Thm 3.1) | not needed | FALSE exact (`10>9`) | C5=3,C7=3,C7²∈[10,11],G27~9 |
| CB | conditional | — | not a product law | verified k=1 only; open k>=2 |

## Exact calibration numbers

`alpha`: C5=2, C7=3, C5²=5, C7²=10, G27=6 (all by bitset branch-and-bound + HiGHS MILP).
`theta`: C5=√5, C7=3.3176672073940954, C7²=11.006915699018139, G27=9 (CLARABEL+SCS and
closed forms). `sqrt10=3.1622776601683795`, `sqrt11=3.3166247903554`.
`minrank`: C5=3, C7=4 (exact F2 exhaustive, 45/49 minimizers), G27<=7 via `I-A` rank 7.
Fractional Haemers witnesses: C5[Kbar_2] rank5, C7[Kbar_2] rank7 over Q/F7/F101.
PSD box exact integer Gram: `V_int=round(10^6 V)`, max non-edge entry
`-16,348,207,668<0`, rank mod 1000003 of 49x10 factor =10.
Nuclear-norm fitting SDP: C5=5.0, C7=7.0 (CLARABEL/SCS).
G27 PSD-box probe: rank6 best max inner product +0.00424, rank7 +0.00544, rank8 -0.1199.
Norm counterexamples: `l_2->l_1`/`l_inf->l_2` squared norms 11,11,129; `l_inf->l_1` H2
norms 2,2,8.

## Files written (all inside this worker scope)

Report: `README.md`, `submission.md`.
Scripts: `scripts/calibration.py`, `scripts/exact_witnesses.py`,
`scripts/certify_signrank_r10.py`, `scripts/psd_signrank_box.py`,
`scripts/matrix_norm_fitting.py`, `scripts/norm_multiplicativity.py`,
`scripts/linfty2_fit.py`, `scripts/g27_box_probe.py`.
Outputs: `outputs/ledger.json`, `outputs/calibration.json`, `outputs/exact_witnesses.json`,
`outputs/signrank_r10_integer_certificate.json`, `outputs/psd_signrank_box.json`,
`outputs/matrix_norm_fitting.json`, `outputs/norm_multiplicativity.json`,
`outputs/linfty2_fit.json`, `outputs/g27_box_probe.json`.

## Single most important missing lemma / falsifier

**CB (even-power box-rank inequality):** prove `1+r_+(C7^{boxtimes 2k})<=11^k` for all
k≥1 (then `Theta(C7)<=sqrt(11)<theta(C7)`), or find a falsifier `k>=2` where
`1+r_+(C7^{2k})>11^k` (first test k=2, `C7^4`). No other candidate in this track
survives all calibration gates; noncommutative/matrix-norm fitting should not be pursued
further.
