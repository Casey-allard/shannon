# Pod S — Phase 27 BLOCKER (task-150, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: enumerate/search 2D hitting planes K≤F7^6 and n9
analogues; compute R_full/RJ/R2/Rphi at uniform K⊥; seek further failures;
certify orbit counts. No finite-only Θ claim.

## VERIFIED — lead K crystal and values

1. Lead K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6): |K|=49,48 nonzero all hit
   {3,4}; K∩B6={0},K∩D6={0},K⊂A6; |K⊥|=2401; K⊥∩D6 size13, weight counts
   {0:1,4:4,5:8},Z=1.8005087624=2401θ^-6. Uniform p: W6p=θ^-6 1 residual
   6.51e−19; exact P6 u1 minimizer (Fourier zero modes+R6 PSD).
2. Values w1,w3,w5 agree: E[a]=2.012287188989; target=1.184960677649;
   C_full=.326405868418; **R_full=−.065347000818 (NEGATIVE)**;
   R_J=.105648766900; R2=.190253473026; R_phi=.328820050559; H=ln2401=
   7.783640596221;L6=6lnθ=7.195571325480; **H−L=.588069270741 positive**.
   **Lead brief H−L≈4.47989 is arithmetic typo; correct .5880692707.**
   EC levels [.494144236,.826584903,.728297467,.924794925,1,1]; EHsum
   1.773029948; Enegsum1.375213884; Ephisum1.513780729.
3. Theory: R_full loses positivity because −ln C_full=1.119613677<target
   1.184960678; full-row collision loses prefix correlation. Hierarchy
   R_full(−.06535)<R_J(.10565)<R2(.19025)<R_phi(.32882)<H−L(.58807). R_full
   still valid lower bound (negative<trivial); refutes R_full positivity only,
   not H−L/R_J/R2/R_phi/TRMI/collision floors. Hitting K⊂A6⇔K∩B6={0};
   Fourier zero modes give exact minimizer. Uniform K⊥ determined by
   D6∩K⊥ weight counts; sequential RJ/R2/Rphi also depend on prefix order.
   Rate≤1/3 cannot reach ρ*; no all-n positivity proof.

## n6 enumeration/order scan (w2,w1,w5)

4. 25 row types, C(30,6)=593,775 multisets, **4,228 hitting multisets**, **7
   GL2/signed-coordinate orbits sizes [28,1008,336,1008,336,1008,504]** sum
   4228. R_full/Eadj/C/target orbit-invariant: R_full range
   [−.065347000818,+.162502422177]; **only orbit6 (lead K) R_full negative**;
   orbit0/2 .16250242; orbit1/3/4/5 .04817111. Eadj range1.528495926–2.012287189.
5. R_J/R2/R_phi NOT coordinate-order invariant. w2 full **5040-order scan**
   (exhaustive prefix DP, validated direct) gives global minima:
   **R_J=−.020398119960 (orbit5)**; **R2=+.021955432225 (orbit5)**;
   **R_phi=+.296847404346 (orbit1)**; R2/Rphi positive all5040; only orbit5
   has R_J negative. **Explicit R_J-failing P6 crystal:** ordered rows
   [[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]] → v1=(0,2,3,1,1,0),
   v2=(1,5,3,2,0,2); |K⊥|2401; K⊥∩D6 size11; hitting/P6 verified residual
   6.51e−19. **R_J=−.020398119960**, R2=.030747107975,R_phi=.328194578473,
   R_full=+.048171111079; w1 independently R_J=−.0203981199593579,
   R2=.0307471079749773,Rphi=.3281945784727502,Rfull=.0481711110785470,
   H−L=.588069270741, EC=[.7346970641,.7376848874,.9582643319,.6928428331,1,1].
   This **refutes R_J positivity at a genuine P6 hitting-plane crystal**;
   R2/R_phi survive there. Lead orbit6 min over orders R_J=+.0221317786,
   R2=+.0597250655,Rphi=+.3273272189; original lead order R_J=.1056487669.
   **No R2 or R_phi≤0 found.**

## n9 (w4,w3)

6. K9=K6lead⊕<(1,2,3)> dim3 hitting: C=.191876770192,E=2.776535152101,
   target=1.634997724655,R_full=+.015904210271 (=−.065347+.081251),
   R_J=.186899977988,R2=.271504684115,R_phi=.481310713513 all positive;
   H−L=6ln7−9lnθ=.882103906111. Three-line direct sum: C=.2031390063,
   Rfull=RJ=R2=.2437536333,Rphi=.4574719889 positive. Random K6+K3:
   69/5000 hit, min Rfull=.01590421,RJ=.06085309,R2=.10320664,
   Rphi=.44933807; zero negatives. General random3×9 0/3000 hit. No n9
   negative found; incomplete classification. w3 n12 K6⊕K6 Rfull=−.130694
   persists, RJ/R2/Rphi positive (.2112975/.3805069/.6576401).

## Audit (w5 final)

7. pass:true,audit_complete:true; discrepancies: lead H−L typo and new
   ordered-crystal R_J<0 failure. w5 independently confirmed orbit5 crystal:
   R_J=−.020398119959306,R2=.030747107975,Rphi=.328194578473,Rfull=.048171111079,
   hitting/P6 residual6.51e−19; w1 appended verification matches. w2 orbit
   counts7/4228; w4 n9 positive only; no R2/Rphi≤0, no n9 negative. No
   finite-only Θ claim.

## REMAINING BLOCKERS

### B1. R_full positivity false at lead K P6 crystal
R_full=−.065347 at exact P6 minimizer; persists n12 K6⊕K6 −.130694. R_full
positivity route dead; R_full still valid trivial lower bound/nonnegative gap.

### B2. R_J positivity false at orbit5 ordered P6 crystal
Full5040 order scan: R_J min −.02039812; R_J order/prefix-dependent; R2 min
+.02195543, Rphi min +.29684740 positive. R_J positivity route dead at some
P6 crystals; no R2/Rphi≤0 found. Need retain order-dependence; coordinate
averaging/ordering matters.

### B3. n9 incomplete/no failure
Only structured K6⊕K3/three-lines/random-sampled n9 planes; no n9 negative
found; complete n9 hitting-plane classification not done. n12 product Rfull
negative but RJ/R2/Rphi positive.

### B4. No all-n proof/counterexample for R2/Rphi
R2/Rphi positive at all tested P6 crystals/all orderings; no universal proof.
H−L actual gap positive .588069; no H−L violation; no finite-only Θ claim;
corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward

> **Hitting-plane crystal verified: lead K R_full=−.065347 (R_J+.10565,
> R2+.19025,Rphi+.32882,H−L+.58807); full5040 order scan finds R_J NEGATIVE
> −.02039812 at orbit5 ordered crystal (R2+.030747,Rphi+.328195,Rfull+.048171)
> — independently confirmed. R2/Rphi positive all5040 orders; one negative
> R_full orbit; n9 samples positive. R_full and R_J positivity routes fail at
> P6 crystals; R2/Rphi no failure yet; n9 incomplete; no all-n proof.**
