# Pod S / W3 Phase 27 — theory of the n6 hitting-plane crystal and which bound fails

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-150, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase27/pod_s_spectral/w3_plane_theory/` only |
| status | phase-27 complete; **hitting-plane crystal verified exact P6 minimizer; R_full=−.065347 negative, while R_J=.105649,R2=.190253,R_phi=.328820 and actual H−L=.588069 positive; only R_full fails among these** |

## 1. Hitting condition, Fourier proof, KKT/P6 membership

K basis v1=(1,1,2,4,6,4), v2=(5,3,2,1,5,6); K={a v1+b v2}: **49 elements**, every nonzero has a coordinate in {3,4} (0 bad). Hence:
* K∩D6={0} (D6={0,±1}^6) and stronger **K∩B6={0}** (B={0,±1,±2}^6); K⊂A6={0}∪{frequencies with some coordinate ±3}.
* **Why exact minimizer:** p=uniform on K⊥. Its Fourier transform is supported on K (characters trivial on K⊥). 1D W1 eigenvalues: λ_{±3}=0, λ_j=1+2u1 cos(2πj/7)>0 for j=0,±1,±2, λ0=1+2u1=7/θ. For nonzero k∈K some coordinate is±3 ⇒ n6 eigenvalue \(\lambda_k=\prod_i\lambda_{k_i}=0\). Only zero frequency survives: \((W^{\otimes6}p)_y=(1/7^6)\lambda_0^6=\theta^{-6}\) for every y. Numerically |Wp−θ^{-6}1|≤6.5e-19 at support and random-y max5.4e-19.
* Since W^{\otimes6}=θ^{-6}J+R6, R6⪰0, p^TR6p=(p^TWp−θ^{-6})=0 (energy m=θ^{-6}), hence R6p=0 and **p∈P6=kerR6∩Δ**; all P6 points are global u1 minimizers. Uniform K⊥ is an exact u1 minimizer/crystal.
* Sufficiency/necessity for uniform K⊥: K⊂A6 (hitting) makes Wp constant; if K contains a nonzero k with all coords inB, λ_k>0 and \hat p(k)≠0 so Wp not constant. K∩D6={0} is implied by hitting but is weaker than K∩B6={0}; the actual zero-mode requirement is hitting {3,4}, not merely avoidingD6.

## 2. Verified values at lead K

K⊥=2401 elements; p uniform. Direct difference enumeration over K⊥∩D6: weight counts `{0:1, 4:4, 5:8}` (13 differences; Z=Σu1^a=1.8005087624=2401θ^{-6} residual1.6e-15).

| quantity | value |
|---|---:|
| E[a] | **2.012287188989** |
| target | 1.184960677649 |
| C_full | **.326405868418** |
| R_full=−lnCfull−target | **−.065347000818** |
| R_J | **+.105648766899** |
| R2 | **+.190253473026** |
| R_phi (sparse6 exact) | **+.328820050558** |
| H(p)=ln2401 | 7.783640596221 |
| 6lnθ | 7.195571325480 |
| **H−L6=ln2401−6lnθ** | **.588069270741** |

All match lead/w5 values (Ea2.012287188989, Cfull.326405868418, Rfull−.065347000818, RJ.105648767, R2.190253473, Rphi.32882005). **Correction:** the brief's "H−L≈4.47989" is an arithmetic typo; actual H−L=ln2401−6lnθ=**.5880692707** (w5 audit output agrees .5880692707). Rfull≤H−L holds trivially (−.065<.588); Rfull is a valid **lower** bound but negative/trivial.

## 3. Which relaxation fails and why; role hierarchy

* **R_full fails at this minimizer:** C_full=m^{-2}Σp_xp_y²W²=E_q[Σ_yK_x(y)²] (or full-row product collision) loses prefix/correlation information; here −ln Cfull=1.119613677 < target=1.184960678 ⇒ R_full=−.065347. It is **not a valid positivity lower bound** (per-x inequality fails in Pod E), and negative R_full does not contradict actual H−L=.588069. This kills only the R_full relaxation as a universal positivity certificate, not H−L or the other bounds.
* R_J=.105649 ≤ R2=.190253 ≤ R_phi=.328820 < H−L=.588069 all remain strictly positive. R_J is Jensen-valid; R2 valid; R_phi valid entropy gap bound; R_full is the only failing member in this hierarchy.
* Actual H−L=EH−target=1.773029948−1.184960678=.588069271 matches; entropy H(p)=ln2401.

## 4. Hitting-plane family: weight enumerator, cosets, limits

* For uniform p on K⊥, q depends on differences d∈K⊥; C_full/E[a]/target are determined by the **D6∩K⊥ weight counts** \(N_a=|\{d∈K⊥∩D6:a(d)=a\}|\): Z=ΣN_a u1^a, E[a]=ΣaN_a u1^a/Z, Cfull=θ^{12}ΣN_a u1^{2a}/2401². Here N0=1,N4=4,N5=8. Sequential R_J/R2/R_phi additionally depend on coordinate-prefix patterns of these differences, not only on the weight enumerator. Coset translates of K⊥ have identical values by translation invariance.
* Hitting K rate is restricted (Alon–Füredi polynomial method for linear K with every nonzero hitting±3: k/n≤1/3; n6 dim2 is tight). K⊥ crystals are exact u1 minimizers but **not** guaranteed to give positive R_J/R2/R_phi; R_full can be negative at rate1/3. Whether some hitting plane yields negative R_J/R2/R_phi is not decided here (w2/w4 scans); no proof all are positive.
* **Product/lift:** R_J,R2,R_phi,R_full are additive under tensor products (verified structure; R_full multiplicative Cfull). n9 direct sum K6⊕H3 (H3 hitting line, rate(2+1)/9=1/3) gives Rfull=.015904210271 (positive; −.065347+.081251), R_J=.186899978, R2=.271504684, Rphi=.481310714; n12 K6⊕K6 gives Rfull=−.130694002 (negative twice), R_J=.211297534,R2=.380506946,Rphi=.657640101. Thus R_full negativity persists under products; R_J/R2/Rphi stay positive for these products. Limits: rate≤1/3 crystal construction cannot reach ρ*=1−lnθ/ln7; no all-n positivity proof.


## 7. Addendum (Phase27 w2 full5040 order scan): R_J is order-dependent and can be negative at a P6 crystal

Recorded from w2 (not rerun by w3): at full5040 order scan orbit5 with coordinate functionals rows `[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]`, uniform on K⊥ gives
\[
R_J=-.02039811996,\quad R_2=.030747,\quad R_\phi=.328195,\quad R_{full}=.048171.
\]
So **R_J can be negative at an exact P6 hitting-plane crystal** for some coordinate order; R_J is prefix/order-dependent because it is \(\sum_i-\ln(E C_i)\) with sequential conditionals C_i. It cannot serve as an order-free universal positivity bound. This is consistent with Jensen: R_J≤R2; a negative R_J is merely a trivial lower bound and does not contradict the positive actual entropy gap. At this orbit R2 and R_phi remain positive (only R2/R_phi survive as positive tested bounds there); R_full was already negative at lead K (and is positive here). Lead K orbit6 has min R_J positive .02213 over orders, while the originally supplied order gave .10564877. The Fourier/hitting/P6-minimizer proof is order-independent; only the sequential R_J diagnostic depends on ordering.

## 5. Files

* `scripts/sparse6_lib.py` — copied sparse n=6 sequential evaluator.
* `scripts/01_verify.py` → `outputs/01_verify_crystal.json` — K/K⊥ enumeration, hitting/D6/B6 checks, Wp residual, weight counts, exact values, products n9/n12.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified/proved:** hitting K⊂A6 ⇔ K∩B6={0}; p=uniform K⊥ is exact P6 u1 minimizer (Wp=θ^{-6}1); all lead values match; R_full negative is an invalid relaxation (or negative trivial lower bound), actual H−L=.588069 positive; R_J,R2,R_phi positive. **Open:** scan all n6/n9 hitting planes for negative R_J/R2/R_phi (w2/w4); relation prefix patterns to negative values; no all-n positivity proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
