# Phase 95 / Pod S / worker `c7-s-w1` — full exact n15 coset spectrum + F2 n15×n9 mixing bound: no lower n24

**Write scope:** only `runs/phase95/pod_s_spectral/w1_n15_coset_spectrum/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Full exact coset spectra; full-kernel/MITM D validation; no D-slicing.

## Bottom line

- **FULL exact n15 coset spectrum over all7^5=16,807 targets computed via FFT convolutions** from K15 current D563; validated against direct coset extraction at t=0 and random/extreme targets (Rphi/R2 differences ≤2.8e−14).
- **t=0 is the UNIQUE global minimum of coset Rphi**: Rphi(0)=**0.6874849560509864** (direct coset D=563 stats .6874849560509917; diff−5.3e−15; baseline .6874849560509868 rounding). **No nontrivial coset has Rphi below baseline; count below baseline=0.** Next lowest nontrivial cosets ±[0,0,0,0,5]/±[0,0,0,0,2] Rphi=.6925543012321791 > baseline. Max Rphi=1.4275840527125538 at code4314/t=[2,0,4,5,1]; t=0 unique min multiplicity1 at tol1e−12; sign symmetry R(-t)=R(t) maxdiff2.66e−15 → **8403 sign-pairs +1 fixed (t=0) =16807**.
- **F2 mix n15×n9 K24=[[U,K15],[K9,0]]**: formula Rphi24(U)=R9_base+Σ_{y∈D9}p9(y) R15(−Uy). Since R15(t) has unique global minimum at t=0 and p9≥0, any U obeys **Rphi24(U) ≥ R9_base+R15(0) = 0.41896528721671067+0.6874849560509864 = 1.106450243267697**. Current n24 record Rphi=**1.0993884731214152**; bound is **higher by .007061770146282** (current−bound negative). **NO F2 n15×n9 candidate can improve current n24.** U=0 attains bound; rows of U in rowspace(K9) also attain bound (gauge-equivalent additive).
- Full-kernel evaluation of U=0 additive blockdiag K24: rank8,D=47×563=**26461**, **full bitmask hitting all5,764,801 tuples bad_all1/bad_nonzero0**, full MITM12+12 D rebuild, full stats: Rphi=**1.106450243267263** (formula1.106450243267697; diff−4.34e−13 rounding), R2=.5677920138551871. Nontrivial single-column j5,target coset ±[0,0,0,0,5] (U last row col5=2): rank8,D=**26341**, full hitting5764800 nonzero bad0, full MITM D/stats Rphi=**1.1078735688113763** (formula1.107873568811899; diff−5.22e−13), R2=.5761885106289384; higher. 1000 random U formula min1.3621876619111977, all ≫bound/current. No lower n24; no new record; no propagation.

## 1. Exact spectrum details (`01_coset_spectrum_n15.json`, `n15_coset_arrays.npz`)

- K15 current rows from Phase91 audit; K9 Kopt A rows given. Coset weights Z(t)=Σ_{x: K15 x=t}u^{wt(x)} **constant=4.349988393135242** (min4.349988393135241 max4.349988393135244 floating) ⇒ conditional coset probabilities well-defined with common Z; FFT formulas exact. Unweighted coset sizes vary: D(0)=563 (other sizes e.g data distribution saved; sizes array in npz; size_distribution in JSON). Coset weight-pattern arrays: Rphi,R2,RJ,Rfull,Ea,target,Z,sizes,Cfull,EC_levels saved in `n15_coset_arrays.npz` (full16807 arrays), plus top20/bottom20, summary distributions.
- Rphi summary min/max/mean/std in JSON; unique min at0; no coset below baseline; worst t at code4314 [2,0,4,5,1]; sign orbits 8403+1. Direct validation at t=0 D563; t=[2,0,4,5,1] D960; t=[1,0,0,0,0] D600; t=[3,2,4,1,5] D844; all Rphi/R2 diffs≤2.8e−14. Spectrum runtime **0.11s FFT**, total script0.25s.
- Note t=0 baseline Rphi direct `.6874849560509917`, spectrum `.6874849560509864`; both consistent with baseline given .6874849560509868 within rounding. No coset with smaller value.

## 2. F2 mixing (`02_f2_mix_n15_n9.json`)

- K_new construction rows top5=[U | K15] (cols0..8=y, cols9..23=x), rows5..7=[K9 | 0_15]. rank8 for all U (K15 rank5,K9 rank3); triangular hitting proof plus full bitmask verify for full-evaluated candidates.
- p9(y)=u^{wt(y)}/Z9, Z9=2.4159773526158603, D9=47; R9base=.41896528721671067, R2_9=.1427565657923504. Weighted formula validated on full U=0 and nontrivial single-column candidate to ≤e−12.
- Lower bound proof: R15(t)≥R15(0) for all t (unique min at0), Σp9=1 ⇒ weighted average ≥R15(0). Thus any F2 U Rphi≥1.106450243267697 > current n24 record1.0993884731214152 by margin−.007061770146282 (i.e. current is lower). Even U with rows in rowspace K9 mapping all D9 y to0 gives additive-bound equality, not lower.
- Single-column formula scan all9 coords over top30 cosets: best bound attained target0; best nontrivial coset weighted value still≥bound; full-evaluated j5 t=[0,0,0,0,5] gave1.1078735688. Full candidate metrics/EC saved in JSON; D changed26461/26341; rank8/hitting bad0 verified.
- **Other mixes:** F2 with any rank≥3 partner requires partner Rphi+R15(0) ≤ current n24; would need partner Rphi<.411903 < current n9 .418965; no known lower partner in this pair. n15 coset minimum at0 means coset-mixing cannot reduce n15/n9 additive result; no other pair/mix improves n24 here. No propagation.

## 3. Caveats

- No lower n24; no new record; all F2 candidates bounded below current so no lower witness exists for this construction; U=0/nontrivial candidates full-verified. Exact spectrum FFT validated; no D slicing in full D validation of candidates (full MITM12+12 n24 D). No Rphi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n15_search_lib.py`, `n9_search_lib.py`, `seed_data.py`, `n24_lib.py`, `n21_lib.py`, `hit_bitmask.py`, `01_spectrum_n15.py`, `02_f2_mix_n15_n9.py`.
- `outputs/01_coset_spectrum_n15.json`, `n15_coset_arrays.npz` (full arrays), `02_f2_mix_n15_n9.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.


## FOLLOW-ON (URGENT) — GENUINE LOWER n33 validated full-kernel (w2 preliminary candidate)

Full validation of w2's F2 n12×n21→n33 candidates saved in `outputs/03_n33_validation.json`:
- **Best single-column candidate U (4×21) only col10=[0,0,0,2] (j10,c1,tcode686):** K33=[[U,K12],[K21,0]] rank11; full D reconstructed exactly as triangular solution set over y∈D21: **D=1,158,705**, Z=25.39064982368501, all D rows satisfy K33 z=0 (residual0). Full stats/EC (full D safe prefix stats; calibrated U=0 diff−3.76e−12 vs current ref): **Rphi=1.5042213188829896** (formula1.5042213188874203; diff−4.43e−12), **R2=.9495632645230083**, **R_J=.6797316305371233**, **R_full=−.7444920496566771**, **E_a=11.805426540549668**, **target=6.951774234796168**, **C_full=.002014705626869371**, EC length33 in JSON. **Genuine lower than current n33 1.5059860904577516; Δ=−.001764771574762 (improvement .001764771574762).**
- **Preliminary candidate U row3 col13=5:** rank11, full D=1,158,705,Z same, Rphi=**1.5043293827860715** (formula1.5043293827902673; diff−4.2e−12), R2=.9488334852307956,RJ=.6784962671081622,Rfull=−.7368213754363389,Ea11.78821128483117,target6.94163681445492,Cfull.002019681528779463; also lower than current by .001656707671680; best single beats prelim by .0001080639.
- **Hitting/rank:** rank11 by Gaussian; **full hitting all7^11−1=1,977,326,742 nonzero tuples bad0 by triangular factor theorem** (K12 full2400 bad0 & K21 full823542 bad0 verified; a=0→bK21 hits, a≠0→aK12 hits); direct bitmask rank11 not run. D full triangular reconstruction exact complete solution set; no D slicing.
- **Propagation:** new n33 record Rphi=1.5042213188829896; Δ=.001764771574762 vs current1.5059860904577516. n54 candidate=n21 D7721⊕new n33: **Rphi=2.4511191290511087**, rank32, D=7721×1,158,705=8,946,? exact in propagation (summary), Z=7.832192218161073×25.39064982368501; additive old n54=n21²⊕n12=2.4528839006258533; new candidate lower by≈.001764771574745 if current n54 equals additive (verify ledger). Periodic n33+21k (n54,n75,n96,...) lower byΔ if current records additive n21^k⊕n12; other n33/n12-mix records conditional. Full propagation fields in `summary.json` `n33_followon_propagation`.
- Official Phase95 n15 spectrum/F2 n15×n9 n24 bound conclusion unchanged; this follow-on is a genuine new lower n33 record from n12×n21 mix.
