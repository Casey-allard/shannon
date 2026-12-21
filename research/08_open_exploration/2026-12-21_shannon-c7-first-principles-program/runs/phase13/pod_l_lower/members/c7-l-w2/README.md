# c7-l-w2 — Phase 13: alpha-closure support for the m=4 quotient graphs

Worker `c7-l-w2`, Pod L (`task-109`). Read Phase-12 outputs/synthesis and
`runs/phase12/.../members/c7-l-w2/`; wrote only here. No binaries/scratch.

## 1. Independent verification of 15/16 witness sets

`scripts/verify_alpha_witnesses.py` rebuilds each quotient graph from its
line rep `H` (using my independent `quotient_set`) and checks every pair of
the supplied `F7^3` points has difference outside `S_H`.

**All available witnesses verified conflict-free (0 conflicts):**

- w5 `m4_witness_*.json`: sizes 15 for `(1,1,2,3)` and `(1,1,1,2)`; sizes
  14 for `(1,1,1,3)`, `(0,1,2,3)`, `(1,1,2,2)` (duplicate best file for
  `(1,1,1,2)`).
- w3 `alpha_quotients.json`: 15-set for `(1,1,2,3)` (its own HiGHS MILP
  `HighsModelStatus.kOptimal`, incumbent 15, upper bound 15.00000000000004,
  78.3 s, 343 vertices/13720 edges).
- w1 `alpha_lower_type*.json`: 15-sets for reps `(1,2,5,5)` deg78,
  `(1,5,1,4)` deg80, `(1,1,6,5)` deg72; 14-sets for `(0,1,5,4)` deg80 and
  `(1,4,3,1)` deg76. All 0 conflicts.

**No 16-set witness exists in hand.** The largest verified independent set
is 15.

## 2. Origin of upper 16 / alpha(C7^4) correction

Authoritative record (PHASE12_SYNTHESIS; Pod V retraction
`P12-CORR-ALPHA108`): **`108 <= alpha(C7^4) <= 112`** (Lean upper 114).
`108` is a *lower* bound, not exact; the Phase-12 Pod-L statement
`alpha(C7^4)=108 => alpha(Q_H)<=15` is **invalid/retracted**.

Any independent m-set `I` in `Q_H` lifts (union of H-cosets) to a `7m`-word
code in `C7^4`, so `7m <= alpha(C7^4)`:

- with certified upper `alpha(C7^4)<=112`: `m <= floor(112/7) = 16`
  (**this is the origin of the upper 16**, no exact 108 needed);
- with bare Lovasz theta: `alpha(Q_H) <= floor(theta(Q_H)) = floor(17.307456)
  = 17`;
- the invalid exact-108 input would give `m<=15`; not valid.

Per-graph MILP (Phase-12/13 w4, ongoing): Phase-13 w4 logs at snapshot show
for deg68 `BestBound ~ -16.0345` (minimizing `-sum x`), i.e. `sum x <=16.0345`
⇒ `alpha<=16` (intermediate, not final); for deg74 `BestBound ~ -15.5122`
⇒ `alpha<=15` (intermediate). These are solver-running bounds, not certified
final results and not used as proven statuses here.

**Lead Phase-13 MILP output is INVALID:** `runs/phase13/.../c7-pod-l/outputs/
alpha_1_1_1_3.json` reports `HighsModelStatus.kOptimal`, `size=343` (all
vertices), `bad_pairs=13377` (=all edges). The script's HiGHS row construction
produced an edgeless/incorrect model; no alpha conclusion may be drawn from it.

Thus certified status (using only own-MILP/verified witnesses and no invalid
inputs): exact alpha=15 for `(1,1,2,3)` (w3 own MILP), and
`15 <= alpha <= 16` for `(1,1,1,3),(1,1,1,2)` from verified 15-sets plus the
lift upper16; `14 <= alpha <= 16` for `(0,1,2,3),(1,1,2,2),(0,1,1,2)` from
verified 14-sets plus upper16. (w4 Phase-12 MILP incumbents/timeouts do not
close the remaining exact values.)

## 3. Theta check (all eight reps; Lovasz theta and Schrijver theta')

`scripts/qh4_analyze.py` (Phase-12 member dir) gives:

| rep | deg | distinct eigs | theta_Lovasz | theta_Schrijver |
|:--|:--:|:--:|:--:|:--:|
| (0,0,1,2) | 62 | 11 | 11.0069156990 | 11.0069156990 |
| (0,1,2,3) | 80 | 32 | **17.3074561722** | 17.3074561722 |
| (1,1,1,2) | 72 | 35 | **17.3074561722** | 17.3074561722 |
| (1,1,1,3) | 78 | 41 | **17.3074561722** | 17.3074561722 |
| (0,1,1,2) | 68 | 47 | **17.3074561722** | 17.1801961276 |
| **(0,1,1,3)** | **74** | **47** | **16.5768640430** | **15.3670249893** |
| (1,1,2,2) | 76 | 50 | **17.3074561722** | 17.3074561722 |
| (1,1,2,3) | 80 | 32 | **17.3074561722** | 17.3074561722 |

So `H=(0,1,1,3)` deg74 is **not** theta-tight: Lovasz theta=16.5768640430 <
17.3074561722 (and theta'=15.367025); the only non-tight other graph is deg62
theta=11.0069156990. Six graphs have Lovasz theta=theta(C7)^4/7, five of
those also have theta'=theta (deg68 has theta'=17.180196<theta).

## 4. Symmetry / automorphism analysis for MILP symmetry breaking

- Each `Q_H` is Cayley on `F7^3`; the translation group `T ≅ (Z7)^3` of
  order **343** acts regularly/transitively. Every nonempty independent set
  can be translated to contain 0, so for MILP one may fix `x_0=1` (already
  used by w4/w3) and use only the 342 remaining vertices. This removes the
  factor-343 translation symmetry.
- The stabilizer of 0 in the affine automorphism group is the linear
  stabilizer `L_H = {M in GL(3,7): M S_H = S_H}`. Computed orders (`|L_H|`):
  - six Lovasz-tight (by orbit index): orbit1 `[0,1,2,3]` deg80 → 12;
    orbit2 `[1,1,1,2]` deg72 → 12; orbit3 `[1,1,1,3]` deg78 → 12;
    orbit4 `[0,1,1,2]` deg68 → 8; orbit6 `[1,1,2,2]` deg76 → 8;
    orbit7 `[1,1,2,3]` deg80 → 4.
  - non-tight: `(0,1,1,3)` deg74 has `|L_H|=8`; `(0,0,1,2)` deg62 has
    `|L_H|=2352`.
  Affine group orders `343*|L_H|`: 4116,4116,4116,2744,2744,1372 for tight
  six; 2744 (deg74), 806736 (deg62). These are **lower bounds** on full Aut;
  I did not certify normality/full Aut order.
- Symmetry-breaking options in MILP: (i) fix `x_0=1` by translation; (ii)
  add lex-leader constraints for generators of `L_H` (orders 4-12 on tight
  six, 8 on deg74); (iii) orbit-branch only one representative per
  `L_H`-orbit; (iv) for alpha upper bounds, the global lift + certified
  `alpha(C7^4)<=112` already gives 16 (theta gives 17); a direct per-graph
  MILP that reaches a dual bound below 16 would strengthen without relying
  on `alpha(C7^4)`.
  The large `L_H=2352` on deg62 suggests exploiting symmetry there is most
  valuable for that non-tight graph.

## 5. Files

- `scripts/verify_alpha_witnesses.py` — independent pairwise verification of
  all w5/w3/w1 witnesses; output `outputs/alpha_witness_verification.json`.
- `scripts/phase13_audit.py` — assembles `outputs/phase13_summary.json`
  (theta table, Aut orders, alpha bounds, invalid-MILP warning).
- Phase-12 `scripts/qh4_analyze.py`, `qh4_aut.py` remain referenced for the
  theta/Aut computation; `outputs/nontight_affine_aut.json` adds deg62/deg74
  affine orders.
- Outputs: `alpha_witness_verification.json`,
  `alpha_witness_verification_stdout.txt`, `nontight_affine_aut.json`,
  `phase13_summary.json`.

All runs `CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no binaries/scratch,
no writes outside this member dir.
