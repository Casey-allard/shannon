# Submission — c7-pod-s/c7-s-w4, Phase 1 (task-55)

**Scope:** `runs/phase1/pod_s_spectral/w4_alternative_closure/` only. Phase 0 read-only input. No strict closure below theta was found; the track produced closure-theory obstructions and one new exactly-theta-tight relaxation.

## Main results

1. **General closure theory.**
   - For any `rho>=alpha`, `F_liminf(G)=liminf_n rho(G^{⊠n})^{1/n} >= Theta(G)` is a valid all-n upper bound without H2/H3. H2/H3 are needed only for spectral-point laws/existence of Fekete limit.
   - **Relative-gap criterion:** if `rho<=f` pointwise for multiplicative `f` with `f(C7)=theta`, then `F_liminf(C7)=theta*liminf_n r_n^{1/n}`, `r_n=rho(C7^n)/theta^n`; strict `<theta` iff `rho(C7^n)<=(c theta)^n` for infinitely many n with `c<1` (exponential absolute deficit). `r_n->1` gives exactly theta.
   - **Fixed-level theta-tightness:** prior Bucket-27 gives `rho_k(C7^n)/theta^n ->1`; hence every fixed-level Lasserre/Terwilliger closure (`F_2` included) has rate exactly theta.
   - **Finite-min theorem:** a finite pointwise min of theta-tight closures (`rho_i(C7^n)<=theta^n`, `liminf root=theta`) still has closure rate theta. The min trick cannot create strictness.
   - **Local redundancy theorem:** for `C7^n`, n>=2, the uniform theta point has density `(theta/7)^n <= (theta/7)^2 <1/3` (using exact `theta<10/3` from `t^3+7t^2-49t+49`). Hence all odd-cycle inequalities (`L c<=L/3<=(L-1)/2`) and clique inequalities (`|K|<=2^n`, `(2theta/7)^n<1`) are satisfied; adding them to any invariant relaxation `R` with value `<=theta^n` does not change its value. Same for `C5^n`, n>=2 (`(sqrt5/5)^2=1/5<1/3`). These cuts can only bite at n=1.

2. **New concrete relaxation `rho_OC` (odd-cycle-closed theta body).**
   `rho_OC(G)=max{sum x: x in TH(G), x(C)<=(|C|-1)/2 for every odd cycle C}`.
   Exact: `rho_OC(C5)=2`, `rho_OC(C7)=3`, `rho_OC(C7^{⊠n})=theta(C7)^n` for all n>=2; `rho_OC(G27)=9`. Closure rate at C7 is **exactly theta**. `rho_clq` (clique-closed theta) equals theta on C5,C7,C5²,C7²,G27. `rho_hyb=min(rho_OC,H_f)` passes G27<=7 (`min(9,7)`) but still closure rate theta. All dead as strict candidates.

3. **VSC closure (least bad finite-level object).**
   Recomputed `VSC`: C5=2, C7=3, C5²=5, C7²=10.936722073 (CLARABEL; matches prior), prior SCS-only C7³=36.5122192204. Roots `3, 3.307071525, 3.317513841 < theta`; `F_VSC(C7) in [3.3175138407, theta]`. Relative gaps `0.09575, 0.006377, 0.0001387` shrink 46× from n=2 to n=3; evidence is theta-tight and no exponential absolute deficit is present. `c=3.30` fails n=2,3; `c=sqrt(11)` passes n=2 but fails n=3 (`36.482873<36.512219`); recorded roots cannot be extended. Not a bound on Theta.

## Calibration numbers

`theta(C5)=sqrt5=2.2360679775`; `theta(C7)=3.3176672073940954`; `theta(C7²)=11.006915699018139`; `theta(C7³)=36.51728326918374`; `theta(G27)=9`; `alpha=(2,3,5,10,33,6)` for `(C5,C7,C5²,C7²,C7³,G27)`.
New `rho_OC`: `(C5,C7,C5²,C7²,C7³,G27)=(2,3,5,11.006915699,36.517283269,9)`.
Clique-closed theta `rho_clq`: `(sqrt5, theta, 5, theta², theta³, 9)`. VSC values as above.
Two-solver theta checks: CLARABEL/SCS agree on C5, C7, C5², C7², G27.

## Laws status

- `F_liminf` validity: PROVED for every `rho>=alpha`.
- Relative-gap criterion / finite-min theorem / local-redundancy theorem: PROVED.
- `rho_OC` validity `alpha<=rho_OC<=theta`: PROVED; monotonicity/submultiplicativity NOT claimed (not needed).
- `rho_clq`: equals theta on calibrated graphs/powers.
- VSC: not submultiplicative exactly (C5: 2<sqrt5 but C5²=5>4); bounded-submultiplicativity H3 not proved; H2 not proved; neither is needed for F_liminf validity, and H3 only matters for spectral-point existence, not rate.

## Files

- `README.md` — full derivations, theorems, calibration table, references.
- `scripts/01_structural_certificates.py`, `scripts/02_odd_cycle_theta.py`, `scripts/03_vsc_recompute.py`, `scripts/04_closure_ledger.py`.
- `outputs/01_structural_certificates.json`, `outputs/02_odd_cycle_theta.json`, `outputs/03_vsc_recompute.json`, `outputs/closure_ledger.json`.

## Single most important missing lemma / falsifier

For the least-bad closure: prove `liminf_n VSC(C7^{⊠n})^{1/n}<theta` via an explicit `c<1` with `VSC(C7^{⊠n})<=(c theta)^n` for infinitely many n, or prove the opposite `VSC(C7^{⊠n})/theta^n ->1` (which makes the closure exactly theta). Recorded n=2,3 relative gaps shrinking 46× point to the latter. More generally: no closure of a locally defined relaxation considered here has been shown to admit the required exponential absolute deficit.
