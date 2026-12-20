# Optimal-face Booleanity: d=4 pilot local lower bounds, epsilon slices, and a certified upper bound at d=2

| Field | Value |
| :--- | :--- |
| Status | **closed** — all four questions addressed; one certified finite-d upper bound obtained |
| Started | 2026-12-20 |
| Question | Does optimal-face Booleanity continue shrinking at d=4 / along epsilon slices, and can RLT-2 / degree-4 SDP or Fourier–clique coupling certify a sub-1 upper bound? |
| Headline | **A symmetry-reduced RLT-2+Shor/PSD LP certifies the exact algebraic upper bound** `Phi_2(theta) <= 157 - 38s - 70s^2 = 0.76770581262025... < 1`, `s=2cos(2pi/7)`, with an exact dual certificate in `Q(s)` and a fully rational enclosure `76783414913/100000000000`. C5² allows 1.0000. |
| No asymptotic claim | This is a finite-d=2 upper bound on the Booleanity parameter. It does **not** by itself prove `Theta(C7)<vartheta(C7)`, and no larger-d or asymptotic theorem is claimed. |

## 0. Pass/Fail summary

| Question | Verdict | Exact result / qualification |
| :--- | :--- | :--- |
| Does `Phi_4(theta)` rebound toward 1? | **No rebound observed; PARTIAL.** | Best feasible local lower bound at d=4 is `0.3277972000` (not converged, 25-seed shallow pilot; residual ~1e-13). All 27 endpoints are below the old .357178. This is only a **lower bound**; it does not prove `Phi4<.357178` globally. |
| Is the supplied `.357178` d=3 trajectory point reliable? | **No — it is not an optimum since larger feasible values exist.** | Feasible local lower bounds/endpoints at d=3 are `0.3742609275` (final FW run) and `.3807423` (unreproduced exploratory scratch run, not in JSON); d=2 reaches `.4327566325 > .429810`. The supplied numbers are prior lower bounds, not certified optima. So no monotone trajectory from those values is established. |
| Does `Phi_d(3.30)` climb toward 1 as d=2→3? | **No local evidence of a climb; not certified.** | Feasible local lower bounds: d=2 `0.575769`, d=3 `0.546710`; all d=3 slice values are below the d=2 ones. These are local feasible values only; no slice upper bound was certified and d=4 was not run. There is a normalization correction to the prompt's quadrature formula (below). |
| Does a degree-4/RLT-2 SDP certify `Phi_2(theta)<1`? | **PASS (RLT-2 variant).** | Exact dual certificate gives `Phi_2(theta) <= U=0.76770581262025...<1`; C5² calibration gives exactly 1.0. The proved object is the symmetry-reduced RLT2+Shor/PSD quadratic-moment LP; a full degree-4 Lasserre SDP was not separately solved. |
| Does Fourier–clique coupling give a constant-gap d-uniform analytic bound? | **No.** | A rigorous per-d trivial bound `Phi_d <= 1 - r_d(1-r_d)/theta^d<1` holds (r_d=frac(theta^d)), but its gap tends to 0 and is tiny for some d. The natural quadratic Fourier-moment LP fails at d≥2 (ratio >1); `max x_0` hits 1 at d=3. No uniform `c<1` proof was found. |

## 1. Definitions and normalization (locked)

`G_d=C_7^{boxtimes d}` on `Z_7^d`, `theta=theta(C_7)=3.317667207394095...`, and `B_0={0,±1,±2}^d`. The face polytope is

```
P_d(theta) = { x ∈ [0,1]^{Z_7^d} :
               Σ_v x_v = theta^d,
               hat x(chi)=0 for all chi∈B_0\{0},
               Σ_{u∈v+{0,1}^d} x_u <= 1 for all v }.
Phi_d(theta) = max_{x∈P_d(theta)} Σ_v x_v^2 / Σ_v x_v
             = max Σ_v x_v^2 / theta^d.
```

`0<=x<=1` is included explicitly and also follows from the clique inequalities for every vertex. `x_v=theta^d/7^d` is always a feasible interior starting point in the affine hull.

For the `rho` slice `P_d(rho)`, replace `sum theta^d` by `sum rho^d` and replace the zero constraints by the exact Lovász complementary-slackness quadratic inequality. **Normalization correction found by the epsilon probe:**
the prompt's RHS is the probability-normalized form. For unnormalized `x` with `sigma=rho^d`, the equivalent correct inequality is

```
Σ_{chi∈B_0\{0}} hat K_Lov^{⊗d}(chi) |hat x(chi)|^2
    <= (7/theta)^d * sigma * (theta^d - sigma)
     = (7/theta)^d * rho^d * (theta^d - rho^d),
```

i.e. the literal RHS `(7/theta)^d (theta^d/rho^d -1)` must be multiplied by `sigma^2=rho^{2d}`. At `rho=theta` RHS=0, exactly recovering the `B_0` zeros. A literal `rho=3.3177>theta` is infeasible; the endpoint used is exact theta. Reproduced in `notes/booleanity_epsilon.md`.

## 2. Prong 1a — d=4 Frank–Wolfe lower bounds

Files: [`checks/booleanity_fw.py`](checks/booleanity_fw.py), [`results/booleanity_fw.json`](results/booleanity_fw.json), [`notes/booleanity_fw.md`](notes/booleanity_fw.md).

At d=4 n=2401, the polytope has 624 real `B0\0` Fourier rows and 2401 16-cliques. The LP oracle is `scipy.optimize.linprog` HiGHS (`highs-ipm`, `presolve=False` at d=4); every candidate is checked by sum/Fourier/clique bounds and an independent FFT check.

All numbers are **feasible-point lower bounds**:

| d | best final FW (this run) | supplied baseline | note |
|---:|---:|---:|---|
|1|0.4917601403|0.491760|matches exact vertex enumeration|
|2|0.4327566325|0.429810|improves prior local lower|
|3|0.3742609275|0.357178|improves prior local lower; an exploratory unreproduced scratch run reached .3807423|
|4|**0.3277972000**|—|best `tensor_u1_pow4_cont`, path .2360→.319984→.327797; NOT converged; 25 seeds/106 LPs/~396 s d4 wall|

At d=4, all 27 recorded endpoints are below .357178; no rebound toward 1 is observed. Seed facts: the `b=1,2` cosine objectives are constant on the affine hull (Fourier support inside B0), so their LP returns an arbitrary vertex; all 128 admissible scaled dual-hyperplane indicators (including the (1,2,3,1) class) are clique-infeasible (min scaled clique max 1.05964); the C7^4-108 code seed is a valid 108-point independent set but has sum 108 < theta^4, so only its LP objective is usable; it reached .304479. These are local searches, not an upper-bound or convergence certificate. Since d=3 itself has feasible lower values above .357178, the old .357178 cannot be a global benchmark. A separate lead FW run reached .3747991262 at d=3, consistent with the higher d=3 values.

## 3. Prong 1b — epsilon-slice local lower bounds

File: [`checks/booleanity_epsilon.py`](checks/booleanity_epsilon.py), [`results/booleanity_epsilon.json`](results/booleanity_epsilon.json), [`notes/booleanity_epsilon.md`](notes/booleanity_epsilon.md).

Local feasible lower bounds (not upper bounds; d4 not run):

| d | rho=3.317667(theta) | 3.30 | 3.28 | 3.26 |
|---:|---:|---:|---:|---:|
|2|0.4327566325|0.5757690542|0.6189289490|0.6739591741|
|3|0.3685684222 (stronger FW runs: .37426–.38074)|0.5467102610|0.5704830421|0.5779018890|

At rho=3.30 the local value decreases from .575769 at d=2 to .546710 at d=3, and is bounded away from 1 in both; no upward trend is seen. This is only numerical evidence: the nonconvex quadratic max has many local maxima, no slice upper bound is certified, and d=4 was not completed. The corrected quadratic slice normalization is as in §1; all feasibility checks pass to ~1e-11–1e-13.

## 4. Prong 2a — certified upper bound on `Phi_2(theta)`

Files: [`checks/booleanity_sdp.py`](checks/booleanity_sdp.py), [`results/booleanity_sdp.json`](results/booleanity_sdp.json), [`notes/booleanity_sdp.md`](notes/booleanity_sdp.md). Independent lead duplicate: [`checks/lead_rlt2_lp.py`](checks/lead_rlt2_lp.py), [`results/lead_rlt2_lp.json`](results/lead_rlt2_lp.json), [`notes/lead_rlt2_lp.md`](notes/lead_rlt2_lp.md).

**Result (exact algebraic dual certificate):**

```
s := 2 cos(2π/7),   s^3 + s^2 - 2s - 1 = 0,
U := 157 - 38 s - 70 s^2 = 0.76770581262025...,
Phi_2(theta) <= U < 1.
A fully rational enclosure:  Phi_2(theta) <= 76783414913/100000000000 = .76783414913.
```

The script uses exact `Fraction` arithmetic in `K=Q(s)` and verifies the dual stationarity/unrestricted sign conditions. The exact dual is compact: five nonzero equality multipliers and four nonzero inequality multipliers; see the note tables. Its dual objective equals `U` exactly. This is a rigorous upper bound for the symmetry-reduced RLT2+Shor/PSD LP, hence for `Phi_2(theta)`.

**Construction (soundness):** Let `x∈P_2(theta)` and `X=xx^T`. Average `(x,X)` over `Aut(C7²)` (order392). Then `x=c·1`, `c=theta²/49`, and `X_uv=a_{orb(v-u)}` has 10 orbit values (the D4 signed-coordinate orbits). Averaging preserves the linear objective and all convex/RLT constraints. The RLT2 constraints used are:

1. `M=[[1,c1^T],[c1,X]]≽0`; in the Fourier basis to `lambda_k>=0` and `lambda_0>=49c²` (the RLT normalization gives equality).
2. Fourier RLT: `X` times each real `B0\{0}` Fourier vector =0, i.e. `lambda_k=0` on `B0\{0}`.
3. Normalization RLT: `1^T X = theta² x^T`, i.e. `lambda_0=49c²`.
4. Box RLT from `x>=0` and `1-x>=0`: `0<=X_ij<=c` (10 orbit bounds each side).
5. Clique RLT: for `b_w=Σ_{u∈w+{0,1}²}X_{0,u}`, `b_w<=c` and `b_w>=5c-1` (10 distinct values).

The LP has 10 orbit variables and only 6 equality + 49 inequality rows. HiGHS primal optimum is `.7677058126202672`; exact dual certificate proves the upper.

**Calibration:** C5² with the analogous `B0(C5)={0,±1}²` has LP optimum exactly **1.0000**, consistent with its explicit 5-point Boolean code `{(t,2t mod5)}` reaching `Phi=1`. The d=1 C7 analog gives `.6038754716097`, matching the known vertex-cap value `U_1^*`. The supplied LP lower `.429810` (now improved to `.4327566325`) lies below the certified upper; `.352616` is a separate TH-benchmark normalization and is not an upper bound. Thus `[.429810, .767705812620]` is the certified input bracket (or `[.4327566325, .767705812620]` with the new local lower).

**Scope:** finite d=2 Booleanity only; no claim on Theta(C7), asymptotic d, projected IDs/promotions, or exact equality of the upper. A full degree-4 Lasserre SDP was not solved; the prompt's RLT-2 variant itself already certifies `<1`.

## 5. Prong 2b — Fourier–clique analytic attempt

Files: [`checks/fourier_clique_probe.py`](checks/fourier_clique_probe.py), [`results/fourier_clique.json`](results/fourier_clique.json), [`notes/fourier_clique.md`](notes/fourier_clique.md).

- **Rigorous per-d bound:** for `x∈P_d(theta)`, `s=theta^d`, `0<=x<=1`, the Booleanity defect `Σx(1-x)` is minimized on `[0,1]^N∩{sum=s}` at `floor(s)` ones plus fractional part `r_d=frac(theta^d)`. Hence
  `Phi_d <= 1 - r_d(1-r_d)/theta^d < 1` for every finite d (theta^d is irrational for every d). At C5², s=5 gives exactly 1, matching its code. The gap is not constant-uniform and can be extremely tiny (`d=21` ≈1.3e-14 in the 100-digit check). So this is not an all-d strict constant-gap result.
- **Fourier identities:** with `g=1-1_{0,1}^d*x`, `G=N-2^d s`, both `hat x` and `hat g` vanish on `B0\{0}`, and `hat g(chi)=-hat K(chi)hat x(chi)` for `chi≠0`. Identities for `A=Σ_{A0}|hat x|²`, `C=Σ q|hat x|²`, `D=Σ Re(Khat)|hat x|²` were derived/verified to ~1e-12.
- **No-go for the naive quadratic Fourier-moment route:** an LP over all nonnegative weights `w_chi` with the pointwise/Parseval inequalities yields upper-to-target ratios `A_upper/(s(N-s))` = `1.000,1.403,2.242` at d=1,2,3; for d≥2 it cannot prove `Phi<1`. At d=3, `max x_0` attains 1 (a feasible point with x(0)=1 and Phi≈.281), so no strict pointwise/sup-norm bound exists.
- **No-clique benchmark:** `H=(1,2,3)^⟂`, `x=(theta³/49)1_H` has correct Fourier zeros and `Phi=.745250679`, but a clique contains two H points, giving sum `2theta³/49=1.4905>1`; hence clique inequalities are essential and this is not feasible in `P3`.
- **Open:** a uniform `c<1` with `sup_d max_{P_d}Phi_d<=c`; a uniform lower bound on `<x,g>/theta^d` for C7 families. No counterexample to either was found.

## 6. Claims ledger

| Claim | Status | Evidence / independent check |
| :--- | :--- | :--- |
| `Phi_2(theta) <= 0.76770581262025 < 1` | **proved / exact dual certificate in Q(s)** | `booleanity_sdp.py` Fraction verification; independent lead duplicate `.76770581262027`; rational enclosure .767834. |
| RLT2+PSD reduction is sound | reviewed derivation | Aut average; M PSD/Fourier/RT inequalities all valid; audit. |
| C5² calibration allows exactly 1 | verified | analogous LP=1.0 and explicit 5-code. |
| d4 local lower `.3277972` | **numerical local lower only** | feasible vector residuals ~1e-13, 25-seed shallow pilot; not upper. |
| supplied d3 `.357178`, d2 `.429810` are maxima | **false** | higher feasible values `.380742`/`.432757`; they are prior local lower bounds. |
| no rebound to1 observed at d4 | numerical only | all 27 d4 endpoints <.357178. |
| rho=3.30 d2→d3 local decrease (.57577→.54671) | numerical only | epsilon script; no upper, d4 not run. |
| exact epsilon slice RHS as in prompt | **needed factor rho^{2d}** for unnormalized x | epsilon normalization test; rho=theta recovery; literal 3.3177 infeasible. |
| `Phi_d <= 1-r(1-r)/theta^d<1` for all d | proved (elementary) | but gap →0, no uniform c<1. |
| uniform analytic c<1 bound via quadratic Fourier moments | **not obtained / no-go at d≥2** | ratio >1; max-entry reaches1 at d3. |
| any change to Theta(C7) bounds | **none** | finite-d Booleanity only. |

## 7. Reproduction

From this campaign directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_sdp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/lead_rlt2_lp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_epsilon.py --d 2 3 --output results/booleanity_epsilon.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/booleanity_fw.py --pilot --out results/booleanity_fw.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/fourier_clique_probe.py
```

The SDP and lead LP take <1 s; epsilon d2+d3 ~171 s; the recorded d4 FW pilot ~400 s, using `--pilot` as recorded. The unoptimized default FW schedule is larger. The independent audit is [`notes/independent_audit.md`](notes/independent_audit.md).

## 8. Bottom line

The campaign **does** deliver a certified strict upper bound at d=2: `Phi_2(theta) <= .76770581262025...,` with an exact dual certificate and a `C5²=1` calibration. That is a real finite-d POVM-parameter separation result. It does **not** prove Theta(C7)<vartheta(C7): no uniform-in-d upper bound was obtained, and all d=3,4 and epsilon-slice values are local feasible lower bounds. The old trajectory `.491760→.429810→.357178` is not a monotone sequence of optima: feasible values at d2/d3 are higher. The best d4 local value `.3277972` is below `.357178`, but shallow and unconverged. The analytic route gives only the per-d elementary strict bound (gap→0) and no-go for the naive quadratic Fourier-moment LP; uniform `c<1` and `sup_d` statements remain open.
