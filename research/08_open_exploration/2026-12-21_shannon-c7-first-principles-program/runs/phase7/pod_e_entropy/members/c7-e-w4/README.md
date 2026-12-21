# c7-e-w4 — Phase 7: weak TRMI(beta) conditional integration, candidate entropy table, structured subgroups and global-search check

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 7; same roster) |
| Target | conditional integration for small beta; known global-candidate entropy H/n and Δ table; structured global candidates (hyperplanes, K^⊥ subgroups, products, direct sums n=4,5,6); search global minimizers near u1 / .56-.60 for Δ<.0980115 or H<(2/3)n ln7 or TRMI ratio<1/16,1/32,.05 |
| Status | **partial / negative counterexample search.** Rigorous rational-interval conditional implication verified for beta=1/8,1/16,1/32,1/20,1/200,.09,.081732: TRMI(beta) ⇒ Θ≤theta exp(−I)<theta (premise unproved; 1/8 premise known false on closed window). All known window global candidates satisfy H≥(2/3)n ln7 and Δ≥.0980115451, sharp equality at u1 hyperplane H and its direct sums; best known TRMI ratio remains .0934110919 at H. New structured K^⊥ subgroups n=4,5 have higher H/n and β; n=6 direct sum returns the same ratio (no ratio→0). No global minimizer with Δ<delta0 or H<threshold or ratio<1/16 was found. FISTA near u1 was stuck at local pH and is not a global search; p1⊗p2 has lower energy for s>u1, so pH is not global there. |

## 0. Outcome in one screen

1. **Rigorous conditional integration (task 1) — independent rational-interval check.**
   `scripts/01_conditional_integration.py` verifies in `Fraction` arithmetic (rational
   atanh/Taylor enclosures for log, alternating bound for exp) the chain:
   R30-1 `(1/n)ln α_n = lnθ − ∫_{u1}^1 Λ_n(s) ds/s`; under TRMI(beta),
   `Δ≤F_s(Λ)`, `I_q/n≥L1(s)−Λ ln(1/s)`, so
   `G_s(Λ):=F_s(Λ)+βΛ ln(1/s)≥βL1(s)`; `G_s` is concave and increasing on
   `[0,2s/(1+2s)]`, with `G_s(1)≥βL1(s)`, so `Λ_n(s)≥x_beta(s)` and
   `Θ(C7)≤θ exp(−∫_{u1}^{3/5} x_beta(s)ds/s)<θ` **conditional on TRMI(beta)**.
   Grid enclosures start at `s_start=111/200=.555>u1` (the tiny `[u1,.555]` piece
   is dropped only for the lower integral bound, so the bound is conservative).
   Certified `Θ` intervals (all `<θ=3.3176672073940954`):
   | beta | Θ interval |
   |---:|---|
   | 1/8 | [3.30936306, 3.30938382] |
   | 1/16 | ** [3.31414533, 3.31415563] ** |
   | 1/32 | [3.31613395, 3.31614118] |
   | 1/20=.05 | [3.31497917, 3.31498815] |
   | 1/200=.005 | [3.31748123, 3.31748662] |
   | .09 | [3.31215850, 3.31217207] |
   | .081732 | [3.31277640, 3.31278894] |
   The beta=1/8 row is logical/consistency only: its premise is known FALSE on
   the closed window (u1 hyperplane ratio .0934110919). For the other rows the
   premise (TRMI(beta) for all global minimizers on the closed window) remains
   unproved; rows with beta>.0934110919 already fail at H/u1. `outputs/conditional_integration.json`, `.log`.
2. **Known global-candidate entropy/Δ table (task 3).**
   Thresholds: `H_thr=(2/3)ln7=1.297273433`, `delta0=H_thr−lnθ=.0980115451`.
   **All known window global candidates pass both H/n≥H_thr and Δ≥delta0.**
   Sharp equality (H/n=H_thr, Δ=delta0): u1 hyperplane H (n=3) and its direct sum
   H⊗H (n=6). Higher margins: p1 n1 H/n=1.527638 Δ=.328376; p2 n2 H/n=1.423267
   Δ=.224005; p1⊗p2 n3 H/n=1.458057 Δ=.258795; p2⊗p2 n4 H/n=1.423267 Δ=.224005;
   n2 at s=.6 H/n=1.367733 Δ=.181535; n2 at .56 H/n=1.413229 Δ=.215676; n3
   refined candidates s=.56-.60 H/n 1.450805→1.349467, Δ .253388→.162790; n3
   S62/S65 local KKT H/n 1.322878/1.332858, Δ .139679/.149998; n4 S20⊗S20
   H/n=1.367733 Δ=.181535. Outside window certified-global n2 crystals
   s=.70-.95 have H/n 1.240864→1.223771<H_thr and Δ .070727→.069889<delta0
   (fail); s=1 codes fail. No window global candidate fails. `outputs/candidate_table.json`.
3. **Structured global candidates (task 2).** All at u1, where `p∈ker R_n∩Δ`
   is a global minimizer with m=θ^−n; our computed energies match θ^−n to
   floating precision. For `K=span(v)`, `p=uniform on K^⊥`:
   | n, v | |K^⊥| | H/n | Δ | beta |
   |---|---:|---:|---:|---:|
   | n=3 v=(1,2,3) (H) | 49 | 1.29727343 | .09801155 | .09341109 |
   | n=4 v=(1,2,3,3) | 343 | 1.45943261 | .26017072 | .27802694 |
   | n=5 v=(1,2,3,3,3) | 2401 | 1.55672812 | .35746623 | .39105381 |
   | n=6 direct sum v=(1,2,3,0,0,0),(0,0,0,1,2,3) | 2401 | 1.29727343 | .09801155 | .09341109 |
   n=4,5 K^⊥ are higher-entropy/higher-ratio; n=6 direct sum returns the H ratio
   (constant, not →0). This matches the lead polynomial-method conclusion that
   linear K^⊥ cannot drive ratio→0; direct sums of 3-block hyperplanes attain
   equality and constant ratio .09341109. `outputs/structured_subgroups.json`.
4. **Mixtures/perturbations around H at u1 (n=3):** `(1−t)p_H+t q` for
   q=p1^⊗3, p1⊗p2, uniform and t∈{0,.05,.1,.25,.5,.75,1}: beta min=.09341109
   (at H), max=.83940960; Δ min=.09801155; H/n min=1.29727343. No mixture lowers
   H/n, Δ or beta below the H values. `outputs/structured_subgroups.json` (mixtures).
5. **Global search near u1 / .56-.60 (task 1) — negative, with a correction.**
   The FISTA run `04_global_search.py` at s=.5552-.565 reported “tie=True” with
   pH, but this is an artifact: FISTA random starts were trapped in the local
   pH basin. Direct energy evaluation shows p1⊗p2 (phase-6 face point) already
   has lower energy for every s>u1: at .5552 pH=.0273934186371 vs p1⊗p2=
   .0273917200142 (diff +1.699e−6); at .56 diff +3.668e−5; at .6 diff
   +4.256e−4. Thus **pH is NOT global for s>u1**, and the FISTA log is not a
   valid global-minimizer search (job stopped at wrap-up; no global_search.json).
   The actual global branches were not certified near u1; known refined n3
   candidates at .56-.60 have Δ .253388→.162790 and H/n 1.450805→1.349467,
   all far above delta0/H_thr. No global minimizer with Δ<delta0, H<H_thr or
   ratio<1/16,1/32,.05 was found. At u1, H itself has ratio .09341109 >1/16.
6. **u1 face entropy floor attempt (task 4).** `H(p)≥(2/3)n ln7` holds on all
   sampled/known face points and is sharp at H (n=3) and direct sums (n=6);
   phase-5/6 random LP vertices/mixes all have higher H/n. Our mixtures only
   increase it. No face point with lower H/Δ was found, but **no all-n proof**
   was obtained; linear subgroup classification is not a proof for general face
   points. Sufficient lemma: if `H(p)≥(2/3)nln7` for all global minimizers on the
   window, then `Δ=(H−L_n)/n≥delta0=.0980115451` and `I_q/n≤lnθ`, giving
   TRMI(beta) with `beta=delta0/lnθ=.081732` (and conditional Θ interval
   [3.31277640,3.31278894]<θ). Still unproved; it fails outside window crystals.

## 1. Formula chain and interval verification details

`F_s(x)=h2(x)+x ln(2s)`, `h2(x)=−xlnx−(1−x)ln(1−x)`. `m1(s)=(1+s−s²)/(5−s²−s)`
on `[u1,.6]` (note `.6<s_A=(√5−1)/2=.61803`), `L1(s)=−ln m1(s)`.
`G_s(x)=F_s(x)+βxln(1/s)`. Derivative in x: `G'_s(x)=ln((1−x)/x)+ln(2s)+βln(1/s)`,
which is decreasing in x and at `x=2s/(1+2s)` equals `βln(1/s)>0`; hence G
strictly increasing on that interval. Second derivative `<0` so G concave;
`G_s(0)=0`, root `x_beta∈(0,2s/(1+2s))`; `G_s(1)=ln(2s)+βln(1/s)≥βL1(s)` is
verified by interval arithmetic for each beta on `[.555,.6]`; concavity then
gives `G_s(x)≥βL1(s)` for all `x∈[x_beta,1]`.
For each beta the script certifies at each grid subinterval rational `xlo`
with `G_upper(xlo)<β L1_lower`, giving `x_beta(s)>xlo` throughout the
subinterval, then sums `xlo*ln_interval(s_{j+1}/s_j)`; `θ_upper=7/(1+2u1_lo)`
with u1 bracketed by exact bisection on `c^3−c^2−2c+1=0`, `c=2cos(π/7)`;
final `exp` is bounded by alternating rational series. `root_brackets` for
s=111/200,14/25,29/50,59/100,3/5 are in `outputs/conditional_integration.json`
(e.g. beta=1/16 at s=.6: x∈[.013366,.013368]). All numbers are conditional
interval outputs, not Θ bounds.

## 2. Candidate-table details

Sources: phase-0 exact n1/n2, phase-1 n2 crystals and n3 refine, phase-6 u1
known products, exact S62/S65 local KKT, plus products and H/H⊗H. n4 product Δ
is normalized correctly: Δ_total=(n1Δ1+n2Δ2)/(n1+n2) (so S20² Δ=.181535,
p2² Δ=.224005, not doubled). Threshold comparisons use tolerance 1e-12; H and
direct sums are exactly at equality analytically (numerically .09801154512 and
1.2972734327). Window failures: none. Outside-window failures: n2 crystals
s=.70-.95 (H/n and Δ below thresholds), s=1 codes (Δ=0).

## 3. Missing lemma / status

* **M-weak:** `H(p)≥(2/3)n ln7` for all global minimizers on `[u1,3/5]` (or any
  uniform `Δ≥c>0` / direct TRMI(beta)>0). Not proved; sharp at H and direct sums;
  holds on all known/sampled window points; fails crystals outside window.
* **M-global:** global-minimizer TRMI/RENYI on `(u1,3/5]` remains open; u1 is
  refuted by H; all-KKT/SOSC refuted by pH; only global minimizers remain.
* **Conditional gap:** TRMI(beta) for any fixed beta>0 on the closed window
  implies Θ<θ by the verified formula; the remaining task is proving such a
  beta (or the H-entropy floor). No finite-only Θ claim; EOH out of scope.

## 4. Artifacts

* `scripts/01_conditional_integration.py` → `outputs/conditional_integration.json`, `.log`
* `scripts/02_candidate_table.py` → `outputs/candidate_table.json`
* `scripts/03_structured_subgroups.py` → `outputs/structured_subgroups.json`, `.log`
* `scripts/04_global_search.py` → `outputs/global_search.log` (partial/flawed FISTA, see §0.5; no json written)
**Read-only inputs:** phase-0/1/2/3/4/5/6 member outputs, phase-6 correction values
(H, pH), briefs/syntheses. Only this member dir written; no pycache; no git.


## 5. Development note on `conditional_integration` (honest status)

During development `scripts/01_conditional_integration.py` hit assertion failures
(u1 polynomial bracketing sign; G(1) interval check). Those were fixed and the
final run completed with `outputs/conditional_integration.json` and `.log`
(rigorous rational-interval enclosures listed in §0.1). This integration work is
**independent** of the root deliverables and may be treated as not used; it is
only a conditional implication, not a proof of TRMI(beta). The earlier
intermediate `AssertionError` logs are not valid outputs.
