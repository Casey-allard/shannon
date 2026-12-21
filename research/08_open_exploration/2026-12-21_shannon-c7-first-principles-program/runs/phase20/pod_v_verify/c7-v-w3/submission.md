# c7-v-w3 — Phase-20 independent adversarial audit: Phase-19 mixture cap RETRACTED (double-p_y bug); corrected R_full=.40320162; Bellman LP equivalent; NO SOS/Handelman certificate; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-131`
**Write scope:** `runs/phase20/pod_v_verify/c7-v-w3/` only; phase0–19 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 20; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase20 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE20_RESULTS` present; **Pod E root absent at close**—worker outputs/READMEs only.
>
> ## CRITICAL RETRACTION — nonproduct mixture `R_full=.11489899`, `c_cap=.01914983` invalid
> - Phase-19 w2 rowmix included `p_y` then `analyze()` multiplied by `p_y` again → weights `W p_y²` (**double-count p_y**). w5 reproduces buggy `C_full=.2666796253`, `R_full=.1148989881`.
> - **Correct mixture `0.8H×H+0.2H2×H2` (`H2=ker(1,2,4)`), support4753:** `m=theta^-6=.0007498995262`, `Λ=.341564751681`, `target=1.206808258269`, **`C_full=.199885639488`**, **`R_full=.403201620267`**, **`R_full/6=.067200270044 > c_H=.027083737`**. Also `E_Z=.1810153742`, `R_rep=.502365052926` (`per-n=.0837275`); `root_B(c_H)=.786078<1`.
> - **Retract `c_cap=.01914983`; restore `c_H=.027083737`.** H/H×H remain tightest tested per-coordinate (`R_full/n=.027083737`). Pod E brief top URGENT CORRECTION, w2 `02_mixture_rep_potential.json`, w4 roots, w5 and my `audit_p20_receipts.py` agree; earlier brief sections stale/superseded. w2 initial mislabeled `Tmat(H1,H1,0.8)` printed H×H `.162502`; later corrected.
>
> ## Bellman potentials/LP — valid finite-DAG equivalence, not independent proof
> - Backward harmonic `W(π)=E[∏ remaining multipliers|π]`; scaled `V=W/ρ^{n−i}` gives `TV=ρ³V` exactly. Root `V=exp(−R+n c)`. Arbitrary nonnegative super-solution minimum root is exactly `Eproduct/ρ^n`; `root≤1` ⇔ target bound—**tautological equivalence**, no shortcut.
> - w5 independent backward potentials A(C-collision)/B(path-prob) for 8 n3 candidates + H×H n6: `TV=ρ³V` residual `<1e−9`; roots H/H×H `=1.000000` saturating at `c_H`; Hdef `.91817265`; p1³ `.5864027`; corrected mixture `.786078`. Independent HiGHS LP n3 H/Hdef (196 vars) min weighted root matches harmonic `<1e−7`.
> - **No admissible potential with root<1 at H/H×H at c_H**; H×H tiny `1.0000000178` is saturation/tolerance. No strict uniform `V/ρ` certificate; no cycle counterexample to corrected R_full; c_H valid at known points but unproved uniform.
>
> ## SOS/Handelman — NO certificate, no dual gap, no separating direction
> - Pod S root verdict: **no actual SOS/Handelman certificate, no rigorous dual gap, no explicit separating direction/counterexample `Q_C0*<0`**. w1 prospective Handelman LP not assembled/solved; w2 sparse Gram/SDP not run; w5 confirms no PSD/rational/primal/dual/gap outputs.
> - **Size obstruction:** P3 343 vars/affine dim218; full degree2 SOS monomials **59,340**; dense symmetric Gram entries **1,760,647,470**; translation degree≤2 orbits174; translation-invariant quadratic Gram vars **5,162,667**; Handelman degree3 monomials **6,843,880**; group order16464, full-group cumulative orbits≤3 = **586** variables vs ~6.8M nonsymmetric. `p≥0` multipliers missing; no LP/SDP solver status/dual/separation. Honest null result—any SOS proof claim unsupported.
>
> ## Tangent `Q_C0*` — finite/local positivity only
> - Normalized `Q_C0=1−lnC0−C_full/C0−target`. At `C0*=.404881769889` (w3)/`.404881748688` (w4): **H min `+.002224761133`**, p_outer tie `.002224761133`; H×H `.1505917187`; uniform `.856718363`; p1 `.0133502148`; p2 `.1616844832`; p1³ `.6075706914`; p1×p2 `.4632692108`. w2 39 points positive, min H `.0022247389`.
> - **H first-order optimal:** feasible tangent LP `min ∇Q(H)·d=+2.5146266578>0` (HiGHS optimal, residual7.3e−13); minimizing ray Q `.002224761→.0269257 (t=.01)→.117007 (t=.05)` and `R_full .08139→.15136` increase. w4 H→uniform rises; w1 SLSQP from `.99H+.01uniform` returns H status4 boundary; random starts/30 vertices positive; no valid P3 negative.
> - `C0=C_H` gives H `.08125` but p_outer `−.35716487` (**C0-choice failure**, `R_full=2.18475>0`); `C0=1` H `−.037884`. w1 earlier “no fixed C0 works globally” corrected: `C0*` works all five known benchmarks. **C0* is finite known-point maximin, not global proof;** no interval B&B/full Hessian/SOS/explicit separating direction.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P20-C1 | nonproduct mixture `.11489899`/`c_cap .01914983` | **RETRACTED double-p_y artifact.** Correct C_full `.199885639488`, Λ `.341564751681`, target1.206808258269, R_full `.403201620267`, per-n `.0672002700>c_H`; root `.786078`; H/H×H tightest `.027083737`; c_H restored. |
| P20-B1 | nonconstant Bellman potential LP | **VALID FINITE-DAG EQUIVALENCE/NO UNIFORM PROOF.** Harmonic `TV=ρ³V`, root `exp(−R+nc)`; LP min root equals harmonic/tautological; H/H×H root1 at cH; no root<1 at H/H×H; no uniform V/ρ/cycle counterexample. |
| P20-S1 | SOS/Handelman/PSD certificate | **NO CERTIFICATE.** No SDP/Handelman LP run, no PSD/rational/dual gap/separating direction; large size obstruction counts; null result only. |
| P20-S2 | tangent Q_C0* finite/local | **VALID FINITE/LOCAL.** H min `.002224761133`/p_outer tie; first-order H gradient LP `+2.514627>0`; rays/random positive; C0=C_H p_outer C0-choice negative only; no global proof/negative Q/separating direction. |
| P20-T1 | Pod L/Theta(C7) | **Pod L ABSENT; Pod E root absent close; NO Θ(C7) PROOF.** no SOS/V/entropy gap proof; no theta-tightness/finite-only Θ; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p20_receipts.{json,out}` — corrected mixture C_full/Λ/target/R_full/root, retracted bug values, Bellman roots, C0* Q values/local gradient, SOS obstruction counts.
- `outputs/phase20_pods_poll.log`; inherited receipts.
- Pod S `PHASE20_RESULTS.md`, w1 scripts, w2 `01_L_and_obstruction.json`/README, w3 `01_qc0star.json`/`d_H.npy`/README, w4 `01_symmetry_orbits.json`/`02_local_Q.json`/README, w5 `c0star_audit.json`/verify/README.
- Pod E updated brief URGENT correction, w2 `01_potential_mixture.json`/`02_mixture_rep_potential.json`, w3 `01_potential_equivalence.json`/README, w4 `bellman_roots.json`/README, w5 `ptc_phase20_report.{json,txt}`.

## 3. Errata / scope notes
1. **Phase19 `.11489899`/c_cap `.01914983` retracted** double-count p_y; corrected mixture R_full `.40320162`, per-n `.06720027>c_H`; root `.7861`; H/H×H tightest c_H `.027083737`; brief/w2/w5/my audit agree; old sections stale.
2. **Bellman finite-DAG LP equivalence tautological:** root `=Eproduct/ρ^n`; H/H×H saturate1 at cH; no admissible root<1 there; no uniform V/ρ proof; tiny H×H root>1 numerical tolerance, not obstruction.
3. **No SOS/Handelman/PSD/dual certificate/separating direction;** w1/w2 not solved; size counts 59,340 monomials/1.76e9 Gram/5.16e6 inv vars/6.84e6 Handelman; null result.
4. **Tangent Q_C0* finite/local:** H min `.002224761133`/p_outer tie; H first-order gradient `+2.514627>0`; SLSQP status4 boundary/random positive; C0=C_H p_outer `-.35716` C0 choice not R_full failure; C0* known maximin not global proof; no negative Q/separating direction.
5. **Scope/Theta:** Pod L absent; Pod E root absent close; no Θ(C7)/theta-tightness proof; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried.

## 4. Bottom line
Phase20 retracts the claimed tightest nonproduct mixture R_full `.11489899`/c_cap `.01914983` as a double-p_y bug; correct R_full `.40320162`, per-n `.06720027>c_H=.027083737`; H/H×H remain tightest per-coordinate and saturate root1. Bellman harmonic/LP minimum root is exactly `exp(−R+nc)`—equivalent to target, no strict uniform V/ρ proof. No SOS/Handelman/PSD certificate, dual gap, or separating direction; large symmetry/SDP size obstruction; C0* tangent `Q>0` on finite known benchmarks and H first-order optimal only, no global proof. Pod L absent; no Θ(C7) proof; corridor unchanged.
