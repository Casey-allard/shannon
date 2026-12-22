# p98r-w2 submission — no rate improvement

**Verdict:** no improvement over `gamma21 = 0.045075458809145327895...` in any
searched outer-A / new-basis / multi-coset / multi-column class. Recurrence-only;
no Θ(C7) claim.

## Key results
1. **Old atoms as outer A.** Only n12 and n21 have cosets below `R_A(0)`:
   n12 `delta=0.003551895255437`, `p*=0.526047541800844`, `gamma=0.046434984543480`;
   n21 `delta=0.000595336259906`, `p*=0.526047541800844`, `gamma=0.045075458809145`.
   n3,n6,n9,n15,n18 have `delta=0`, gamma `0.0508302, 0.0494746, 0.0465517,
   0.0458323, 0.0455638`.
2. **New bases as outer A** (exact min over the full coset space via
   `R_new(t1,t2)=R_B(t2)+sum_v P_{t2}(y_j=v)R_A(t1+v t_A)`):
   n24new, n30new, n36new, n39new have `delta=0` (no lower coset);
   n33new and n42new inherit exactly `delta21` and `p*=p*21`.
   Best candidate **n42new: gamma = 0.0450758726252135**, still above gamma21
   by **4.138e-7**.  Structured `R_new(0)` matches Phase95/96 records to
   `<1.2e-14`.
3. **F2[n21] chains m=0..8 (n=21..189).** Exact restricted coset recursion:
   `delta_m=delta21`, `p*_m=p*21`, min coset `(0,...,0,6)` (seed block −t*),
   `R_Cm(0)` matches Phase97 DP to `<1.8e-14`; gamma_m strictly above gamma21
   for all m, approaching from above with positive numerator
   `L0 - delta21 p* = 1.960e-5` (`L0=0.0003327769733`, `delta21 p*=0.0003131751761`).
4. **Rank-1 / multi-column.** Exhaustive rank-1 on n3,n6,n9,n12 (d<=7)
   equals best coordinate for A=21 and A=12; sparse pairs n15,n18,n21 never
   beat best single coordinate; dense ILS matches best coordinate; exact
   Hmax(d<=7) in [.745,.909], hill-climb .90908 for n15/n18/n21; rank>=2
   bound negative at H=.90908 (`-0.00454` n21, `-0.00118` n12); direct
   rank-2 trials all negative (< -0.048).

## Files
- `README.md` (full tables, method, caveats)
- `resume_scripts/01_atoms_newA.py`, `02_rank1_multicol.py`, `03_chain_depth.py`, `quick_probe.py`
- `resume_outputs/01_atoms_newA.json`, `02_rank1_multicol.json`, `03_chain_depth.json`
- `submission.json`

## Caveats
Float64 checks against audited Phase95/96/97 values; exact rank-1/Hmax only
for d<=7; n15/n18/n21 rank-1/multi-column evidence is heuristic (ILS/hill-climb),
though rank2 inequality is rigorous conditional on Hmax. No new D/rank/hit/Decimal
receipt since no candidate improved. EOH out of scope.
