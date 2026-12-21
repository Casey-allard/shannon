# c7-pod-e — Pod E lead (entropy / global optimization / proportional rank)

**Timeline:** tree-6be26c8968d658d3 · **Shared task:** task-49 · **Role:** pod lead
**Write scope:** `runs/phase0/pod_e_entropy/` (root deliverables) and
`runs/phase0/pod_e_entropy/members/c7-pod-e/`.

## Mission

Seek a new all-`n` upper-bound mechanism for `Theta(C7) < vartheta(C7)` in the
entropy / global-optimization / proportional-rank family: a C1/SP/G2 entropy
inequality, a type-adaptive weighted-C5 spectral point that avoids the killed
fractional-Haemers relaxation, or a mixed Lovasz–Motzkin proportional-rank kernel
with a proved strict gap. Definition first; exact small calibration; one isolated
missing all-`n` lemma or exact obstruction.

## What the lead did

1. Read campaign `DIAGNOSIS.md`, `PLAN.md`, `README.md`; repo `PLAN.md` Track W/M/C1;
   prior reports: weighted-C5 type-adaptive W-01, C1/SP stress test, Step-21
   `spectral_synth` S1/S3/S4, cycle-20/21 mixed-LM, `m3-global-certificate`,
   grand-blackboard `W6_C1`/`W6_SP`, `c1-at-n4`/`c1-at-n5`.
2. Wrote the shared `POD_BRIEF.md` and spawned the five direct workers
   `c7-e-w1 .. c7-e-w5` in one parallel batch (6 members total).
3. Independent calibration, `scripts/lead_constants.py` →
   `outputs/lead_constants.json` (exact `Fraction` where possible):
   - `s7 = 2 cos(pi/7) = 1.8019377358048383`, root of `s^3 - s^2 - 2s + 1 = 0`;
     `u1(C7) = 1/s7 = 0.5549581320873712`;
     `vartheta(C7) = 7 s7/(s7+2) = 7/(1+2u1) = 3.317667207394096`;
     `vartheta(C5) = sqrt(5) = 2.23606797749979`, `u1(C5)=1/phi=0.6180339887498948`.
   - Exact `n=1` Motzkin–Straus minimum at `s=3/5` over all 127 supports:
     `m_1(3/5) = 31/101`, attained on the 5-state support `{0,1,2,3,5}` with weights
     `(25,10,10,25,31)/101` (and its rotations; 15 KKT supports total per w4).
   - `W_{u1}(C7) = theta^{-1} J + R`, `R >= 0`, min eig of
     `W_{u1} - theta^{-1}J` is `~ -3e-16` at n=1 and `~ -1.4e-15` at n=2; numerically
     confirms `W_{u1}^{tensor n} - theta^{-n} J^{tensor n} >= 0` and `m_n(u1)=theta^{-n}`.
   - Independent SDP `scripts/lead_lambda_c5.py` → `outputs/lead_lambda_c5.json`:
     minimizing `-sum P_i log x_i` over the C5 theta-body Gram representation gives
     `lambda(C5,U)=0.8047189574 = log sqrt5` and
     `lambda(C5,P*)=0.1417522505` (matches record `0.141752247105` to `3e-9`); the
     optimal theta-body point at P* is
     `x = (0.976641, 0.051697, 0.021758, 0.021758, 0.946703)`.
   - G27 correction (w5 exact): 27-line collinearity graph = SRG(27,10,1,5); exact
     `alpha(G27)=6` (72 maximum sets), `vartheta(G27)=9` by rational primal/dual,
     `rank(I-A)=7` ⇒ `6 <= Theta(G27) <= 7 < 9`. (The brief's "alpha=7" is a typo;
     the calibration quartet only requires `Theta(G27)<=7<9=vartheta(G27)`.)
   - Weighted pentagon `P* = C5[359,19,8,8,348]`: `alpha_w = 367` (max at `{0,2}`),
     diagonal-code weight `sum_i q_i q_{2i} = 134753` (exact; `a=2,b=0` code),
     `|q|=742`; recorded `theta_w = 367.5885577389`, `lambda(C5,p*) = 0.141752247105`,
     `alpha_w^3 = 49475407` (record).
   - Recorded mixed-LM: `Psi_{2,1}(C7;1) = 10.4341959791`, `Psi_{2,1}(C5) = 5`,
     `Psi_{2,1}^infty(C7)=7+vartheta=10.317667207394095`,
     `Psi_{3,2}=30+vartheta`, `Psi_{4,3}=33 vartheta`, `Psi_{2,1}(C7;1)^{1/2}=3.2302006`.
   - W32.3 window: `(2.109916264, sqrt5]`, lower endpoint `= 7/vartheta(C7) = 2.109916264174742`.

## Lead-level structural findings (for root OBJECT/BLOCKER/LEDGER)

1. **Mixed-LM superadditive envelope (exact).** With
   `M_{d,k}=L_{u1}^{tensor(d-k)} otimes (I+A)^{tensor k}` and
   `Psi_{d,k}=1/min_{p in Delta} p^T M_{d,k} p`, one has
   `Psi_{d1+d2,k1+k2} >= Psi_{d1,k1} Psi_{d2,k2}` (test on product distributions
   `p=q otimes r`). Hence for rational `theta`,
   `Theta_mix(theta) := lim_{k/d->theta} Psi_{d,k}^{1/d} = sup_d Psi_{d,theta d}^{1/d}`
   (Fekete along the ray), `f(theta)=log Theta_mix(theta)` is **concave** on `[0,1]`
   with `f(0)=log vartheta`, `f(1)=log Theta(C7)`, and the tensor floor
   `Psi_{d,k} >= vartheta^{d-k} alpha(C7^k)` gives
   `f(theta) >= (1-theta) log vartheta + theta log Theta`. (These are proofs, not
   numerics; the Fekete step is the standard superadditive-limit theorem.)
2. **Conditional affineness obstruction for Track M.** If for every `d` the sequence
   `k -> log Psi_{d,k}` (`k=0..d`, beta=1 values) is discretely convex, then
   `log Psi_{d,k} <= (d-k) log vartheta + (k/d) log alpha_d`; dividing by `d` and
   sending `d -> infinity` along `k/d -> theta` yields `f(theta) <= (1-theta)log vartheta
   + theta log Theta`. Combined with the tensor-floor lower bound, `f` is affine:
   `Theta_mix(theta) = vartheta^{1-theta} Theta(C7)^theta`, so Track M is an exact
   equivalent reformulation of the original problem, with no strict-gap lever.
   Numerical support from the record (`beta=1`): slopes of `k -> log Psi_{d,k}` are
   increasing at `d=2` (-0.053435, -0.042503), `d=3` (-0.050329, -0.041368, -0.009580),
   `d=4` (-0.044190, -0.036814, -0.020273, -0.013638). **Missing Lemma:** prove this
   discrete convexity for all `d` (or find the least `(d,k)` with strict violation,
   the first possible signal of a strict concave gap).
3. **C1/SP data at s=3/5 (from exact minimizers; w4 `outputs/`).** Exact/numeric
   values at n=1,2,3 (n=3 is the saved exact `p*`: support 87,
   `m*=2218112/77998197`):
   - n=1: `H=1.5116641164`, `Delta=0.3305308041`, `E[a]=0.2299584797`,
     `Var_q(a)=0.1770775773`, `Vh=0.0565348259`, `q_x=0.7700415203`,
     `I_q=2H(p)-H(q)=1.0636646285`.
   - n=2: `H=2.7354657601`, `Delta=0.1815351781`, `E[a]=0.2998087542`,
     `Var_q(a)=0.3161472329`, `Vh=0.0936715720`, `q_x=0.7533031297`,
     `I_q=2.2192454100`, `H(Y|X)=0.5162203501`, `C1=0.2606271414`,
     `Theta_n=-0.1288040889`, `Gamma=0.0448112380`.
   - n=3: `H=4.0483999361`, `Delta=0.1627902029`, `E[a]=0.3888611069`,
     `Var_q(a)=0.4467794713`, `Vh=0.1671534248`, `Vr=0.3272502369`,
     `C1=0.3959177196`, `Theta_n=0.2763884852`, `Gamma=0.0597646172`,
     `q_x=0.7056065226`, `I_q=3.3613891099`, `H(Y|X)=0.6870108262`.
   - Scaling observation: `Delta/I_q = 0.311 (n=1), 0.0818 (n=2), 0.0484 (n=3)`.
     If `Delta_n` has a positive all-n floor and `I_q` grows linearly in `n`, then a
     constant-`beta` two-replica inequality `Delta_n >= beta I_q` cannot hold for all
     `n`; any two-replica target needs an `n`-dependent factor or a per-coordinate
     RHS. This is a scaling diagnostic, not a disproof of an appropriately scaled
     inequality (see w1).
   - Exact decomposition: `Delta_n = (H(p)-H_2(p))/n + (1/n) log(1/q_x)` with
     `H_2=-log||p||_2^2`, `q_x=||p||_2^2/m`; both terms are `>= 0`.
4. **Weighted-C5 landscape.** `C(C5,U)=lambda(C5,U)=log sqrt(5)` is the unique known
   equality case of `C <= lambda`; `lambda(C5,P)+lambda(C5,sigma_*P)=H(P)`.
   W-01's killed relaxation was the type-refined fractional Haemers `H_f` because
   `H_f(C5)=5/2 != sqrt(5)` (uniform calibration failure), not a proof of no gap;
   the status of `F_{H_f}(C5,P)` vs `lambda(C5,P)` for non-uniform `P` is open and
   is a valid (non-theta-tight) upper-bound family at each `P` even though it is not
   a calibrated spectral point. See w2 for new definitions / obstructions.

## Worker outcomes (all five delivered)

- **c7-e-w1** (`candidate`): proposed **TRMI(1/8)**: at every global minimizer
  `Delta_n(s) >= (1/8) I_q(X;Y)/n` on `s in [u1, 3/5]`; holds at all exact
  n=1/n=2/n=3 computed minimizers (min ratio `0.145288` at p*, n=3), exact
  rational interval certificate on the n=1 Branch A window (`[277479/500000,3/5]`,
  100 cells), fails outside the window exactly at `s=1` crystals and for unscaled
  constant-beta forms (scaling proof: `I_q/n >= ln(theta u1)=0.610399` and
  `Delta<=ln 3`). Conditional on TRMI: `Theta <= 3.3140073572 < theta`.
- **c7-e-w2** (`obstruction`): defined the new **collective-handle theta entropy**
  `Lambda_coll(U,P)` (symmetrized Bessel / Bombieri-Fock norm); proved it collapses
  exactly to Marton's `lambda(C5,P)` for every orthonormal representation and type,
  so `f_coll = vartheta` and no strict gap. Isolated **asymmetric symmetrization
  lemma SL** (`M_n(U,P)=||m_{P,n}||`) for the direct-handle extension; tested n<=4.
- **c7-e-w3** (`partial`): Track M definition sheet; proved soundness,
  supermultiplicativity, concavity/endpoints, tensor floor; new all-d proof
  `Psi_{d,k}(C5)=5^{d/2}`; d=2 convexity rigorous from U21-2b; beta=1 lab proxies
  d<=6; conditional affineness obstruction under discrete convexity (L);
  `(L)` at d=6 forces `alpha(C7^6)>=1112` (or `>=1121` with K2 cover), a
  falsifiable prediction above the 1109 record; DNN tightness and decoupled
  K2-parity ceiling refuted as sub-vartheta mechanisms; missing all-d lemma M2.
- **c7-e-w4** (`candidate`): proposed **EOH(9/20,1/2)**:
  `Delta_n(s) >= (9/20) Lambda_n(s)^{1/2}` on `s in [14/25,3/5]` at global
  minimizers; combined with proved reverse entropy-slope bound
  `Delta <= F_s(Lambda)=h_2(Lambda)+Lambda ln(2s)` forces `Lambda >= x0(s)>0`;
  exact calibration n=1,2,3 (min ratio `0.452159` at p*, n=3), dense grids;
  fails at local KKT S62/S65 (`0.340542`, `0.358362`) and mixtures; proved
  structural lemmas (atom cap, cap-defect entropy, crystal equivalence, exact n=1
  phase diagram); conditional on EOH: `Theta <= 3.3165802608 < theta`.
- **c7-e-w5** (`obstruction`): 26/26 + 15/15 PASS calibration harness and
  convex-corner obstruction analysis. Verified all constants incl. exact
  `alpha(G27)=6`, `vartheta(G27)=9`, `alpha_w`, `theta_w`, `lambda(C5,P*)`.
  No natural corner family enters the window: any corner containing `VP(C7)` has
  `f(C7)<=7/3<alpha`; `C_theta=TH(bar G)` cannot be improved by restricting;
  blends/caps fail C3/C4/G27/Theta_lo conflicts. Declared convention warning on
  literal C4 (complement overlines) and isolated missing admissible corner functor.
- **lead**: verified constants (`lead_constants.py`), C5 theta entropy
  (`lead_lambda_c5.py`), superadditive envelope and conditional affineness
  theorem for Track M, and scaling diagnostics for two-replica inequalities.

## Files

- `scripts/lead_constants.py`, `outputs/lead_constants.json` — lead calibration.
- `scripts/lead_lambda_c5.py`, `outputs/lead_lambda_c5.json` — C5 theta-body entropy SDP check.
- `submission.json` — machine-readable summary of this member.
- Root deliverables (`OBJECT.md`, `CALIBRATION.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, `POD_REPORT.md/json`) are authored by the lead in the pod root.
