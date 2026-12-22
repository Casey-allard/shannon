# c7-e-w1 (resumed p98r-w1) — Phase98 outer-A spectra, rank1 maps, rate derivation

Pinned Python: `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`.
All new work is under `resume_scripts/`, `resume_outputs/`, plus this README and submission at member root.
Baseline target: recursive F2(n21 outer) rate `gamma21 = .04507545880914502` (float64; Phase97 .04507545880914533), `p* = .5260475418008436`.

## Verdict
**No strict improvement found.** Best alternatives are either strictly worse or an **exact tie** with gamma21. No Theta claim; recurrence-only.

## Findings
1. **n42new structured spectrum (exact).** Using exact Fourier pushforward of the ternary cube under `y -> (K21 y, y_10)` (all 7^7 syndromes; `max|sum_c mu - 1| = 6.7e-16`), the rank-14 coset spectrum of n42new = F2(n21,n21) (closure recipe, inner a=e_10) reduces to class0 of the outer n21 and is evaluated for all 7^7 `t_D`:
   - `R42(0) = 1.8934998254350366` (matches Phase97 closure value to 1.8e-14)
   - `min R42 = 1.8929044891751308` at `(t_C=0, t_D=(0,0,3,0,0,6,0))`
   - `delta42 = 0.000595336259905821 = delta21` exactly
   - `p*_42 = p* = 0.5260475418008436`; `gamma42 = .04507587262521353 > gamma21` by `+4.138e-7`.
   Outside-span bound: n21 spectrum >= R0+.055886067 outside span(t*), so only class0/t_D in {0,±t*} can attain the global min; all other t_C classes are safely above.
2. **n24new structured full spectrum (exact, 7^8).** `R24(0)=1.0992368116137647`, `min=R24(0)` at zero coset, `delta24=0`, `p*_24=.4968534945908337`, `gamma24=.0458015338172402` (worse).
3. **Old atom spectra n3/n6 (full enumeration).** No coset below R0: n3 R0=.1524906629536505 (min other .180682), n6 R0=.2968474043 (min other .30086218). Confirms n9/n15/n18 none from Phase97.
4. **Alternative inner functional for n42new (all 7 coset-sensitive coordinates).** With inner `a=e_j`:
   - **j=13 (active fixed-point coordinate) gives an exact tie**: `R_A0=1.8935179381200178`, `delta_A=0.0006628072716263755`, `p*_A=p*`, `gamma_A=.04507545880914502 = gamma21` (diff 0.0 float64). Identity: `p*=p_a/(1-p_t+p_a)` with `p_a=q0_13=.46642920129523735`, `p_t=q1_13=.5797618105524005`, `p_t-p_a=lambda21=.11333260925716315`.
   - All others strictly worse: j=10 +4.138e-7; j=9 +3.527e-7; j=12 +1.599e-6; j=8 +2.607e-6; j=4 +3.154e-6; j=15 +6.838e-7; invariant coords (q0=q1) have delta_A=delta21 and R_A0 >= j=10 case.
   - General structural tie: if `D` satisfies `R_D(0)-gamma21*n_D = delta_D*p*` and the chosen inner coordinate is a fixed-point pair `(p_a,p_t)` with `p*(1-p_t)=p_a(1-p*)`, then `A=F2(n21,D)` ties gamma21. So composite outer factors can tie, not beat.
5. **Exhaustive rank1 linear-functional optimization** `F(a)=sum_y p_B(y) w_A(a.y)` over all a in F7^{d_eff} for outer A in {n21,n12} and sources n3,n6,n9,n12 (d_eff 1,3,6,7): the maximizer is always (an original) coordinate functional; no non-coordinate functional beats the best coordinate in the full objective (large `P(a.y!=0)` values are offset by ±2/±3 coset penalties). n21 source has d_eff=13 (not exhaustively enumerable); Phase97 SA/ILS found coordinate best, consistent with our structure.
6. **Additive products** of n21/n12 atoms: `R0=sum R_i, delta=sum delta_i, p*_A=p*` => `gamma_A` equals weighted average = gamma21 exactly (tie); adding any atom with delta=0 or rate>gamma21 strictly worsens.
7. **Other outer factors excluded by drop bounds**: required delta thresholds (brief) for n24/n30/n33/n36/n39/n42/n45/n48/n57/n60/n66/n72 are .0331/.0254/.0318/.0216/.01675/.000626/.0332/.042/.0216/.0167/.0331/.0254. Achievable drops are bounded by delta_C+delta_D <= .004147 (n12+n21), so all except n42 are impossible by >7x; n42 is exactly computed above (worse or tie). Rate gamma12=.04643498 > gamma21.
8. **Rank>=2 / multi-column maps**: no new positive; Phase97 bounds/search remain; our exhaustive rank1 confirms the best single-column functional is already optimal for small sources.

## Files
- `resume_scripts/01_mu_fft.py`, `resume_outputs/01_mu_n21.json`, `01_mu_fft.log` — n21 Fourier pushforward mu and n42 class0 structured spectrum.
- `resume_scripts/02_func_scan.py`, `resume_outputs/02_func_scan.log` — partial exploratory pnz scan (not used as proof; full objective in 03 supersedes).
- `resume_scripts/03_exact_gain.py`, `resume_outputs/03_exact_gain.json/.log` — exhaustive full-objective rank1 scan for d_eff<=7.
- `resume_scripts/05_small_n24.py`, `resume_outputs/05_small_n24.json/.log` — n3/n6 spectra, n24new full structured spectrum, rates/p*.
- `resume_scripts/06_alt_inner.py`, `resume_outputs/06_alt_inner.json/.log` — alternative inner coordinates for n42new (exact tie at j=13).
- `resume_outputs/07_summary.json` — machine-readable final summary.

## Caveats
Structured spectra n24new/n42new computed in float64 (validated against closure R42 to 1.8e-14); n3/n6 spectra full enumeration; exhaustive rank1 only for d_eff<=7; negative over general multi-column/rank>=2 and over d_eff=13 n21 functionals relies on Phase97 bounds/SA (not formally re-proved here). Closure/corridor unchanged.
