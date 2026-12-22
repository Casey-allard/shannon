# c7-e-w3 — Phase 97: theory, fixed points, exact validator, asymptotics, propagation, cosets/multi-column bounds

**Member:** `c7-e-w3` (Pod E, Phase 97). **Status:** FINALIZED.
All writes are inside this member directory. Pinned interpreter:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All scripts are self-contained (own libraries `own_lib.py`, `hit_lib.py`, `mitm30_lib.py`, `lib96.py`, `reclib.py`; only read-only comparisons against peer outputs are made).

## Headline results

1. **Recurrence pmax formula and fixed points are exact.**
   For a hitting block `A` at target coset `c*t_A`, the new max coordinate mass is
   `H_{A,c}(p) = max(p, max_k [(1-p) q_{A,0}[k] + p q_{A,c}[k]])` (verified exact against the
   explicit coordinate formula for all first-level nested records; q-vectors reproduce
   Phase96/97 peer values to <=1.7e-16).  Its least fixed point is
   `p*_{A,c} = max_k a_k/(1-b_k+a_k)` with `a_k=q_{A,0}[k]`, `b_k=q_{A,c}[k]`.
   For every `c` of `A=n12,n21` this equals
   `p* = 0.5260475418008435153238273859896598040768669968576175172599...`
   (n21 and n12 agree to 159+ digits; difference < 1e-159; w1 sees a difference only past 160 digits).
   Active coordinates: n21 `k*=13`, slope `c=0.11333260925716318`; n12 `k*=10`, slope `0.1371721198339503`.
   `H_{A,c}(0)=pmax_A<=p*`, `H_{A,c}(p*)=p*`, `H_{A,c}` convex => `pmax<=p*` is invariant.
2. **Asymptotic rate theorem (exact).**
   With `lambda_21 = (R_21(0)-delta_21 p*)/21 = 0.04507545880914532789506210472726768...`
   and `lambda_12 = 0.04643498454347987000804413665103061...`:
   every recurrence word built from atoms `{n3,n6,n9,n12,n15,n18,n21}` with additive
   products and single-column coordinate F2 mixing (`A in {n12,n21}`, any coset `c=0..6`)
   satisfies `R_phi(n) >= lambda_21 * n`; repeated `A=n21, c=1` towers attain `R_phi(n)/n -> lambda_21`.
   Per-step check: every action's increment `R_A(0)-delta_{A,c} p` is `>= lambda_21 n_A` on
   `[0,p*]`; for n21 c=1 equality holds at `p=p*`; all other actions are strictly worse.
   Empirical: min `R_phi/n` at n=9996 is `0.045075492100159216` (gap `3.33e-8` above lambda_21);
   additive-only propagation stays at `0.0450824577` (n=9999), well above lambda_21.
3. **Finite tower limits: linear growth + periodic intercept, no limit cycle.**
   From n>6000 the best DP states have `R_phi(n)-lambda_21 n` hitting residue-class
   offsets modulo 21: `0: 0.000332777, 3: 0.017445402, 6: 0.022096205, 9: 0.013380102,
   12: 0.016647086, 15: 0.011382708, 18: 0.008810047`.  The single-chain analytic intercepts
   `R_s - lambda s + delta (p*-p_s)/(1-c)` reproduce all single-chain residues
   (n3 .0174464, n9 .0133801, n15 .0113827, n18 .0088100, n21 .0003328); residues 6 and 12
   are additive combinations.  `pmax` converges monotonically to p* (slope c=0.113333 per
   n21 step); after saturation the max-coordinate tie is non-canonical (see D caveat).
4. **Exact records validated independently.**
   Rebuilt all seven atoms, all eight Phase95 records, `n30new`, all 16 nested pairs,
   the eight Phase96 first-level nested candidates and the second-level `n66` tower with own
   exact Decimal recurrence: R_phi agrees with 260-digit tokens to <=1.3e-139, D/rank match
   all published values, pmax matches to <=3.3e-209.  `n54`: best `B=n42,A=n12`
   `2.450731391890805354...` vs `B=n33,A=n21` `2.450808337968850014...`.
   **All 3233 new records n=303..9999** (Phase97 w1) were replayed from their recipes with
   the independent scalar exact evaluator: max `|dR_phi| = 6.6e-115` (limited only by our
   140-digit precision vs w1's 210-digit tokens), max `|dpmax| = 9.9e-141`, ranks `n/3`
   all match.  Cross-checks: w2's independent DP rows agree in R to `3.64e-12` (float) and
   pmax to `1.1e-16`; w5's exact extension table agrees to `3.9e-16`.
5. **Propagation.**
   Exact 260-digit additive (min-plus) DP over `blocks95` reproduces w5's Phase95
   `new_DP_records` for all n<=300; over `blocks96` it reproduces Phase96 w3's
   `06_phase96_tokens` for all n<=300; 84 improved lengths vs Phase95 (all 3k, 45<=3k<=300
   except 48,51).  Extended to N=10000 the additive DP reproduces w1's `R_add_96` exactly
   (`0.0` diff) and `R_add_base` to `5.7e-12`; recurrence closure beats additive-96 at all
   3233 lengths beyond 300.  All-copy lowering thresholds for every block are in
   `outputs/03_propagation.json` (N=300 exact rows, N=3000 summary); several blocks have
   zero-slack ties (`min_positive_drop` ~1e-259 at some lengths), so required drops are
   listed exactly per length.
6. **Cosets / multi-column.**
   Only `c=±1` is improving for n12/n21 (`delta_21=5.953362599e-4`,
   `delta_12=3.551895255e-3`); `c=2..5` have `delta<0` and candidate
   `R'=R_B+R_A(0)+|delta|p > R_B+R_A(0)` (worse than additive), hence can never improve
   any source; `c=6` is the same coset as `c=1`.  For `A=n9,n15,n18`, `R_A(0)` is the strict
   spectrum minimum (0 below-baseline cosets; loss_min .0726785/.0050693/.0151945), so no
   F2 mixing can improve.  The per-step lower-bound theorem excludes all alternate cosets at
   every tower length as well.
   For the **eight original source blocks** the disjoint-spanning-basis hyperplane bound
   `gain(rank>=2) <= delta - (delta+loss_min) L_B` is recomputed independently; with greedy
   packings continued until below the coordinate gain it excludes both `A=n21` and `A=n12`
   rank>=2 maps on all source blocks (final table in `outputs/06_multicol_and_cosets.json`).
   For nested sources rank>=2 is **not** rigorously excluded here: w1's `07_rank2_nested`
   SA search and w2's `04_alt_multicol` heuristics find only negative gains; a rigorous
   hyperplane bound would need a lower bound on `P(psi!=0)` for all nonzero functionals on
   nested D sets (open residual).
7. **R2 linearity verified.**
   `R2_new = R2_B + (1-p) R2_A(0) + p R2_A(t)` is exact (linear), verified by materializing
   the 22,755-row n24new D and running the exact Decimal trie; R_phi, R2, Ea, target all
   match to <=2.1e-116.  R_J is the non-linear `-ln` of the level-averaged collision
   (matches the mixture formula), and the "average -ln" formula gives R_J, not R2.
8. **D-size tie caveat (not a record-R issue).**
   `D_size` depends on which equal-`pmax` coordinate is designated for the next F2 step.
   At the p=p* saturation different implementations/precisions choose different ties:
   w1 (210-digit strict >) vs w2 (float saturation at 1e-16) disagree from n=369 on
   (w2's `D_size` for n=369 is 1394477585... vs ours/w1 convention 1394251780...);
   our exact evaluator matches w1's reported `D_size` on 29/35 records where w1 exposes it,
   differing only on saturated records (4500,6000,7500,9000,9996,9999).  R_phi, pmax and
   rank are convention-free and match exactly.  Do not treat `D_size` as canonical beyond
   the first-level records without specifying the tie rule/coordinate.

## Files

| path | what |
|---|---|
| `scripts/own_lib.py`, `hit_lib.py`, `mitm30_lib.py`, `lib96.py` | own independent libraries (copied from this member's Phase96 verified work; no peer code imported) |
| `scripts/reclib.py` | exact symbolic recurrence evaluator (full pnz + scalar R/pmax/rank/D, strict/saturation tie modes) |
| `scripts/01_theory_fixedpoints.py` | hitting scans, own spectra n9/n15/n18, exact q for all cosets, fixed points, rates, orbits; **PASS 34/34** |
| `scripts/02_exact_records.py` | exact replay of atoms/Phase95/Phase96/Phase97 w1 recipes; **PASS 318/318** |
| `scripts/03_propagation.py` | exact additive propagation DP, N=300 reproduction, N=10000 extension vs w1, thresholds; **PASS 4/4** |
| `scripts/04_asymptotics.py` | independent Pareto DP N=1200, tail offsets/intercepts, per-step lower-bound theorem checks; **PASS 44/44** |
| `scripts/05_validate_extension.py` | independent exact validation of all 3233 new records + w2/w5 cross-checks; **PASS 9/9** |
| `scripts/06_multicol_and_cosets.py` | own full spectra n12/n21, collision max, disjoint-basis hyperplane bounds original eight, alt cosets; see output |
| `scripts/07_r2_linearity.py` | direct 22755-row exact trie test of R2 linearity and R_J non-linearity; **PASS** |
| `outputs/01_theory_fixedpoints.{json,log}` | q tables, exact coset R, fixed points, rates, orbits |
| `outputs/02_exact_records.{json,log}` | exact tokens, D/rank/pmax for Phase95/96 records and all 51 w1 recipes |
| `outputs/03_propagation.{json,log}` | DP rows, samples, thresholds |
| `outputs/04_asymptotics.{json,log}` | DP cross-checks, tail/residue/intercept diagnostics, lower-bound checks |
| `outputs/05_validate_extension.{json,log}` | 3233-record validation, w2/w5 cross-checks, D tie notes |
| `outputs/06_multicol_and_cosets.{json,log}` | spectra, L packings, bounds table, alternate cosets |
| `outputs/07_r2_linearity.{json,log}` | direct exact R2/R_J verification |
| `outputs/_baseline/` | read-only copies of this member's Phase96 exact tokens/receipts used as inputs |
| `submission.json`, `submission.md` | machine/human handoff |

## Reproduce

```
cd <this directory>
for s in 01_theory_fixedpoints 02_exact_records 03_propagation 04_asymptotics \
         05_validate_extension 06_multicol_and_cosets 07_r2_linearity; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/$s.py \
    > outputs/$s.log 2>&1
done
```
(`06` greedy packing is the slowest; it stops once each bound is below the coordinate gain.)

## Honest limitations

* All results are finite-level `R_phi` recurrence/certificate statements; no global Theta(C7)
  claim; corridor unchanged; EOH out of scope.
* Multi-column/rank>=2 rigorous exclusion is only for the eight original (materializable)
  source D-sets.  Nested sources have heuristic-only negative searches (w1 07, w2 04).
* `D_size` depends on the pmax-coordinate tie rule at saturation (see caveat 8).
* `R_J`, `R_full` are non-linear under F2 mixing (only R_phi, R2, Ea, target, HminusL are
  exact mixtures); phase97 R_phi validation does not validate R_J statements.
