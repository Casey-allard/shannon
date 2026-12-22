# LEDGER (Phase 31) — Pod E, task-161

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-31 results | Status |
| :--- | :--- | :--- | :--- |
| F1 | **H-periodic family / quotient** | K n9 best-R2 rows (4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3); H=K⊥117649; G/H≅F7³ size343; p_q(x)=q(Kx)/|H| Fourier support K⊂A9 ⇒ P9 all q. All343 vertices q=δ_s translates uniform H: R2+.006290758767102833,Rphi+.5164315747890063,RJ−.020822570099733,Rfull.003175785,Ea2.801243955546,target1.649547815037,H−L.882103906111. THIS K Rphi .516431574789; global .429682791149 different plane corrected | **proved/verified** |
| Q1 | **Correct evaluator** | X syndrome s~q(s); row s weights q(s+Kd)W_d/Z0, d∈D9 19683 offsets, all343 syndromes counts39–65, Z0=2.41597735261586 constant; single-trie q(Kd)W/Z0 only row s=0 invalid general. Uniform q R2 6.33239469706435,Rphi6.65939601972818 (=9×uniform n1 .703599411/.739932891),RJ6.332394697. w1 cost vertices.751s,dense.19s | **verified** |
| P1 | **All342 pairwise mixtures** | w2 q=(1−t)δ0+tδg all342 nonzero g,21-pt t grid+Brent,19,494 evals. any_R2_le_0=False,any_Rphi_le_0=False. Per-g minima all at t=0 vertices .0062907587671/.516431574789; mixtures increase. Max R2 1.001204752295 g(3,5,6)t.5; max Rphi1.361423107694 g(1,0,0)t.5. w1/w5 check g(1,0,0)t.5 true .9549758168/1.3614231077; w5 sampled60 positive minR2.255556389 g(0,0,1)t.9,minRphi.770501813 g(1,0,2)t.1 | **exhaustive pairwise positive** |
| O1 | **Full343-simplex optimization** | w4 PARTIAL: 10 vertex reps baseline; uniform baseline; 8 dense Dirichlet R2 3.93984–6.09097,Rphi4.38743–6.44445; 5 dense perturbations around vertex eps.02,.05,.1,.2,.5 R2 .151824509,.366517613,.726872519,1.436583713,3.378015225,Rphi .687647208,.914227379,1.262762922,1.981725117,3.869622628 all above vertex. SLSQP/projected-gradient multi-start NOT completed (dense~2–3s; earlier script error); optimum unproven. w3 no concavity/analytic optimum/obstruction | **partial; incomplete** |
| T1 | **Theory w3** | Fourier support K (W eigenproduct0 on K\{0}), constant mode Wp=θ^-9 1 ⇒ exact P9 u1 minimizer; quotient enumeration all343 syndromes counts39–65,W(t)=Z0 constant,sum343Z0=(1+2u)^9=828.680231947; pairwise mixtures empirically increase; no analytic obstruction to R2≤0; R2 tiny .00629,Rphi robust .51643 | **partial** |
| M1 | **Missing** | completed multi-start full-simplex SLSQP/projected optimization; analytic proof/obstruction; no R2/Rphi≤0 in vertices/all342 pairwise/dense samples; no all-n proof; no unconditional Theta bound; no invalid support-E L | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit w5** | PASS4/4 docs present: quotient.vertices_uniform_H; quotient.uniform_q; quotient.sampled_pairwise_mixtures; audit.phase31_inventory. Independent correct evaluator; all343 vertices baseline; THIS K Rphi .516431574789 flag; uniform q matched; sampled60 positive; w2 all342 minima/max match; w4 full-simplex not delivered at audit but partial outputs present final root | **audit PASS** |

## Verdict

- **H-periodic p_q all in P9; all343 vertices (affine cosets) give R2
  `.0062907587671`, Rphi `.516431574789` (this K; global `.429682791` other
  plane). Correct X-averaged quotient evaluator verified.**
- **All342 pairwise coset mixtures scanned: no R2/Rphi≤0; minima all at
  vertices; mixtures increase; max values R2 1.001204752, Rphi 1.361423108.**
- **Full343-simplex optimization only partial: dense Dirichlet/vertex
  perturbations all above vertex; SLSQP/projected-gradient multi-start not
  completed. No proof/negative; R2/Rphi positive tested; full optimum open;
  no unconditional Theta bound; corridor unchanged; EOH out of scope.**
