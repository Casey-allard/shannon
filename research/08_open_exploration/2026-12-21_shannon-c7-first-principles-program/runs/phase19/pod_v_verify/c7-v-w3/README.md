# c7-v-w3 — Phase-19 independent adversarial audit: Bellman V=1 contraction REFUTED; canonical W equivalent to target; tangent Q valid/no SOS; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-128`.
**Write scope:** `runs/phase19/pod_v_verify/c7-v-w3/` only (phase0–18 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase19 dirs pod_e_entropy,pod_s_spectral,pod_v_verify; **pod_l_lower ABSENT**. Pod S/E root PHASE19_RESULTS/README absent at close—worker outputs/READMEs only.

## Bellman V=1 contraction REFUTED at tested thresholds
- M_i(pi)=E[C_{i+1}C_{i+2}C_{i+3}|pi]; tight threshold exp(-block target-3c), c=.027083737; loose exp(-block target).
- H u1 maxM=.5878471828: tight .5878471828 ratio1.0; loose .63760453 ratio.921962; H×H same. H all49 prefixes ratio1 tight boundary.
- FAILURES: p1³ maxM=1.0 at x=5 deterministic triple (x2=x3=x4=5; prob .0273843) vs tight .6096729 ratio1.640224, loose .6612776 ratio1.512224. p1xp2 M=.868401 ratios1.35870/1.25267; p2 n2 .868401 ratios1.15210/1.09135; S62 ratio1.40364/1.29410; S65 ~1.41870/1.3080; p*1.32299/1.21974; p1⁴/p2²/p1⁶ similar.
- Refutes ONLY uniform V=1 pointwise contraction. Overall R_full positive: p1³ .61499971,p1xp2 .46591458,p2 .26091468,S62 .24157123,p* .23834819,H .08125121,HxH .16250242. No R_full≤0/cycle/counterexample; no V/ρ/LP/SOS potential found.

## Bellman operator theory — valid equivalence, not proof
- T_A (C multipliers) root gives E[Z]=E[prod C_j] ⇒ R_rep route; T_B (path probabilities q_j(Y_j)) root gives C_full=E[prod q_j(Y_j)] ⇒ R_full route. n3 M_A=EZ vs M_B=Cfull differ p2,p1xp2,S62,S65,p*,S20; coincide H/uniform/p1 powers/HxH.
- Canonical W_A=E[prod remaining C|pi] eigenvalue1; W_B=E[prod remaining path probs|pi] eigenvalue1; scaled V=W/rho^{n-i} gives T V=rho³V exactly. Root V≤1 ⇔ EZ≤rho^n or Cfull≤rho^n ⇔ target R_rep/R_full positivity. State-dependent super-solution equivalent to target, not independent shortcut. No explicit potential/rho proved.

## Tangent cubic L_C0/Q_C0 — valid finite bound; no SOS/global proof
- lnC≤lnC0+C/C0−1 ⇒ L_C0=1−lnC0−C_full/C0−T≤R_full, equality C0=C. Correct Q=m²L=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a; prompt formula had extra m²/C0 and missing m target; w1/w4/w5 flag corrected.
- H at C0=1 L=−.03788422978 (negative tangent NOT R_full failure); at C0=C_H L=R_full .08125121109; C0 roots [.402908846,.905589638]. p1 L1 .1524022, p2 .1585076,p1³ .2289047,p1xp2 .1985705,uniform .0228611,HxH −.2456384,p_outer −.8761566 at C0=1; at C0=C equal R_full.
- Five known incl p_outer common C0 [.402908846,.405824366], maximin C0*=.404881749 minL=.002224737>0. w2 39-pt minimax C0=.588 minLB .0812511773 (slightly below H Rfull by3.4e−8, finite only). w1 random vertices at C_H minQ .31936>0; SLSQP minQ .08125121108766 p_min−1.55e−14 infeasible slack not feasible below H.
- NO SOS/PSD/Gram/dual certificate; w2_sos_moment only tangent values; w4 explicitly no SOS/convexity; Q cubic nonconvex; single C0 not multiplicative; no universal cubic inequality/global window proof. No negative R_full found.

## Prior erratum — invalid Phase18 abstract nonordering witness; retract my citation
- Phase18 synthesis: abstract witness R_full=4.4394>R2=.0173 used unnormalized q entries (ΣZ=.0236) invalid; my Phase18 audit cited it—retract. Nonordering true with valid normalized 2×2×2 Dirichlet sample R_full=1.01614>R2=.93996; w3 example E lnZ−ln Cfull=−.056048 gives R_full<R2. R_full remains valid lower bound on H−L (my Phase17 error remains corrected).

## Deliverables
- `submission.json` —5 candidates,6 errata.
- `submission.md` — full report.
- `scripts/` — audit_p19_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p19_receipts.{json,out}, phase19_pods_poll.log.

**Bottom line:** V=1 three-step Bellman contraction refuted at positive-probability prefixes (p1³ M=1 ratios1.640/1.512; H/H×H tight1; many fail), but overall R_full positive. Canonical W eigenvalue1 scaled ρ³ equivalent to target, not independent proof. Tangent L_C0 valid finite lower bound; H at C0=1 negative tangent; five-point maximin C0*=.404882 minL=.0022247; no SOS/PSD/global proof. Prior nonordering witness invalid unnormalized, retracted; normalized example exists. Pod L absent; no Θ(C7) proof; corridor unchanged.
