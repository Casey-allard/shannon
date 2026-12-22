# W3 Phase-27 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-150, tree-6be26c8968d658d3). **Scope:** only `runs/phase27/pod_s_spectral/w3_plane_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Hitting condition, Fourier proof, P6 membership

K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6): 49 elements; every nonzero has coordinate in{3,4} (0 bad). Hence **K∩B6={0}** (B={0,±1,±2}), K∩D6={0}, K⊂A6.

p=uniform on K⊥ (|K⊥|=2401) has Fourier support K. W1 eigenvalues zero at±3, λ0=1+2u1=7/θ; for any nonzero k∈K some coordinate±3 ⇒ n6 eigen product0; only zero mode survives ⇒ **(W^⊗6 p)_y=θ^{-6} for all y**. Numeric residual ≤6.5e-19 support/random y. W^6=θ^{-6}J+R6 with R6⪰0; p^TWp=θ^{-6} ⇒ p^TR6p=0 ⇒ R6p=0 ⇒ **p∈P6=kerR6∩Δ**, exact u1 minimizer. Hitting K⊂A6 is sufficient; if K had nonzero vector all coords inB, Wp not constant.

## 2. Verified values

Difference weight counts K⊥∩D6: **{0:1,4:4,5:8}**; Z=1.8005087624=2401θ^{-6} residual1.6e-15.

| quantity | value |
|---|---:|
| E[a] | **2.012287188989** |
| target | 1.184960677649 |
| C_full | **.326405868418** |
| R_full | **−.065347000818** |
| R_J | **+.105648766899** |
| R2 | **+.190253473026** |
| R_phi | **+.328820050558** |
| H=ln2401 | 7.783640596221 |
| 6lnθ | 7.195571325480 |
| **H−L6=ln2401−6lnθ** | **.588069270741** |

Matches lead/w5 values. **Correction:** brief's "H−L≈4.47989" is arithmetic typo; actual .5880692707 (w5 audit agrees). Rfull≤H−L true (−.065<.588), trivial negative lower bound.

## 3. Which relaxation fails / hierarchy

R_full=−lnCfull−target with Cfull=E_q[Σ_yK_x(y)²] loses prefix correlation: −lnCfull=1.119613677 < target1.184960678 ⇒ **Rfull=−.065347**. It is not a valid positivity lower bound; negative Rfull does not contradict actual H−L=.588069. Only R_full fails among tested hierarchy: Rfull(−.06535) < R_J(.10565) < R2(.19025) < R_phi(.32882) < H−L(.58807), all others positive. Actual H−L=EH−target=1.773029948−1.184960678=.588069271.

## 4. Family/limits

- Uniform K⊥ values determined by D6∩K⊥ weight counts N_a: Z=ΣN_a u1^a, E[a]=ΣaN_a u1^a/Z, Cfull=θ^{12}ΣN_a u1^{2a}/2401². Sequential R_J/R2/Rphi also depend on prefix patterns of these differences. Coset translates same values.
- Hitting linear K rate≤1/3 (Alon–Füredi; n6 dim2 tight). Crystals exact minimizers but Rfull can be negative at rate1/3; whether other hitting planes give negative R_J/R2/Rphi open (w2/w4).
- Products (additive): n9 K6⊕H3 gives Rfull=.015904210271>0, R_J=.186899978,R2=.271504684,Rphi=.481310714; n12 K6⊕K6 gives Rfull=−.130694002, R_J=.211297534,R2=.380506946,Rphi=.657640101. Rfull negativity persists under products; R_J/R2/Rphi positive here. Rate≤1/3 cannot reach ρ*; no all-n positivity proof.

## Addendum (w2 full5040 order scan)

Recorded w2 result: orbit5 rows [[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]], uniform K⊥ gives **R_J=−.02039811996**, R2=.030747, R_phi=.328195, R_full=.048171. **R_J is order/prefix-dependent and can be negative at a P6 crystal**; it is not an order-free universal positive bound. Negative R_J is a trivial lower bound (R_J≤R2) and does not contradict the actual positive entropy gap. R2 and R_phi stay positive there; R_full already failed at lead K. Lead K orbit6 min R_J over orders is +.02213 (given order .10564877). Fourier/hitting/P6 minimizer proof is order-independent.

## Files

- `scripts/sparse6_lib.py`, `scripts/01_verify.py` → `outputs/01_verify_crystal.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified/proved:** hitting K⊂A6 ⇔ K∩B6={0}; uniform K⊥ exact P6 minimizer; all lead values match; Rfull negative invalid relaxation, actual H−L=.588069 positive; R_J,R2,Rphi positive. **Open:** all n6/n9 hitting planes for negative R_J/R2/Rphi; prefix-pattern relation; all-n proof. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
