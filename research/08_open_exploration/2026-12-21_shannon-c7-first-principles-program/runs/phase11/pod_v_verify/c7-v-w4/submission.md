# c7-v-w4 — Phase-11 independent audit: Pod A CE/entropy claims, n=2 global certification, exact rational bounds, root/docs

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-103`
**Window:** 2026-12-21 16:28–16:35 EST. Write scope: `runs/phase11/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 11 candidates (`A11-01..A11-09`, `S11-01`, `ALL11-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Pod A or relevant Pod S phase-11 material; no certified counterexample to the entropy gap or to global optimality of the n=2 candidates was found.** Corridor unchanged: `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954`; no unconditional Θ bound; no finite-only Θ claim.

### Main new result — CE uniform positivity REFUTED (A11-01)
The Phase-10 CE inequality remains valid pointwise, but **its right-hand side is NOT uniformly positive**, so it cannot prove the entropy gap. At `s=u1`, uniform `p_x=7^{-n}` is a global minimizer for every n (Fourier support `{0}`; `W^{⊗n}p=θ^{-n}1`; `p∈ker R_n`). `Λ=2u1/(1+2u1)=.5260475418008435`, `t=(θ/7)^n`, and
`CE RHS = h((θ/7)^n) − nΛln(1/u1)`:

| n | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| CE RHS | **+.3820198910** | **−.0868324511** | **−.5902503553** | −1.03921421 | −1.43594052 |

CE→−∞ while actual gaps `H−L=n ln(7/θ)=.7466482615n>0`. Hyperplane n3 CE `+.11745586` < weak target `.2248616` < strong target `.2940346`; n3 max-atom vertex CE `−.01113`, random n3 LP vertices/coset mixtures negative CE while actual gaps positive. My independent `audit_ce_uniform.out` matches Pod A w3 and Pod S. **CE theorem true; uniform positivity false; no entropy-gap counterexample.**

### n=2 exact local certificates (A11-03, VALID exact)
At s=.56/.58/.60, exact rational KKT candidates:
- `.56=14/25`: `m=13190812676266797/144694809804295625=.0911629981345412`, support21
- `.58=29/50`: `m=60526034141811/655999347571844=.09226538771089599`, support20
- `.60=3/5`: `m=143104/1534511=.09325707016762995`, support20

All p positive sum1; **exact support KKT residual 0**; energy=m; **exact positive off-support dual slacks** (min `.00037983906/.00327419090/.00669372849`); true tangent Hessian min eigenvalues **`.124271482/.109743941/.096264535>0`** ⇒ strict local minima. Support orbits size98/stabilizer4; `.58/.60` same orbit, `.56` distinct. w5 entropy interval floors pass at these candidates (`H−17/16L` lower `.278421/.242365/.210164`).

**Audit catches in w1 raw JSON:** `residual_max≈.181/.161/.181` is bogus (script used support ordinals instead of `support[i]`; actual exact residual=0, confirmed by w2/w5 and my receipt); `tangent_eig_min≈0` is the trivial constant-vector zero because script drops largest instead of zero eigenvector; true min tangent eigenvalues positive `.1243/.1097/.0963` (w1 03 + my receipt). Root uses correct values; `second_order_local_min=true` conclusion valid. **Only local KKT, NOT global optimality.**

### n=2 global — still OPEN (A11-04/A11-05)
- **NEW rigorous exact rational all-window lower bound (w5):** at `s0=55495813208737/10^14<u1`, `m_rat=908519569864053/10^16=.0908519569864053`, `Wint` 24×49 rank24, `P=Wint^T Wint/scale²` exact PSD, `N=A2(s0)−m_rat J−P` entrywise ≥0 exact, identity exact. Monotonicity in s ⇒ **`m2(s)≥m_rat` for all s∈[u1,3/5]**. My `audit_n2_rational_bound.out` independently verifies N≥0 exact, P Gram PSD, identity exact, s0<u1, m_rat value. This is `1.52958e-8` below `θ^{-2}=.0908519722822`; rigorous bracket at u1 `[.0908519569864,.0908519722822]`, but gap to .56 candidate is `≥.000311026` ⇒ **global optimality not proved**.
- **K1/DNN:** K1 lower `.56 .091080363083` (numeric SDP only), `.58 .091954596054` (numeric only), `.60 .092765173` exact rational prior Phase6/7 (`92765173/1e9`, gap `.000491897`); K1 gaps `8.2635e-5/3.1079e-4/4.9190e-4`; closes ~73% of DNN→candidate gap at .56. **DNN bounds are floating solver outputs, not rigorous:** SCS `.56 .090852073974/.58 .090852205887/.60 .090851152034`; CLARABEL `.090851972235/.090851971397/.090851971757`; disagree ~1e-6. Root §0 table lists DNN `θ^{-2}=.090851972282` for all s—shorthand, not literal solver values (SCS .60 below θ^-2; CLARABEL below θ^-2); root §1/w5 correctly label DNN floating/not certified. w2's own K1 SOS run returned SCS infeasible (~62s, likely quotient bug), not used. No K2/higher cert; w5 single add/remove/swap neighborhood found no better valid KKT (finite); w4 translation average `.091722449>candidate .091162998`; M=W⊗W indefinite for s>u1; B&B coarse no closure.

### Entropy gap / reductions (A11-02/A11-06)
No proof any positive uniform c/β, `H≥L_n+c n`, or `H≥(17/16)L_n`; no certified counterexample. Valid: `H≥H2=L_n+ln(1/q_x)`; exponential collision `q_x≤e^{−c n}` ⇒ gap `cn` ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ (sufficient, unproved). Conditional Rényi-2 row bound `H(Y|X)≥−ln(B/m²)`, `B=Σ p_xp_y²M_xy²≤m∥p∥²`, gives `≤H2 gap−nΛln(1/s)≤H2 gap`, dominated by H2; Rényi family trivial ≤L_n; max atom only `q_x≤1`.

### Supporting finite structure & Pod S
- **A11-07 VALID finite:** w1 260 projected-gradient starts×300 iters at .56/.58/.60: best .56 `.09118998096` above candidate; .58/.60 match candidates; grid no lower. Orbit classification size98/stabilizer4; `.58/.60` same, `.56` distinct; tangent min5 positive; no higher zero modes. w4 translation average worse; λ_min(K_T)>0; K1 gaps; finite searches not proof.
- **A11-08 docs:** root PHASE11_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS present by16:32; honest global-open/no-proof/no-counterexample, CE obstruction, no finite-level Θ. Minor flags: w1 raw JSON residual/tangent bugs; root DNN column shorthand; w2 K1 SOS bug not used; no material overclaim.
- **A11-09 overall Pod A:** local n2 exact; global open; CE route insufficient; no Θ bound.
- **S11-01 Pod S corroboration:** CE negative at uniform global minimizers n≥2 (n4 −1.0392,n5 −1.4359) and other n3 face points; actual gaps positive; no new proof/counterexample; targets open; no finite-only Θ. Consistent.

### Verdict table
| id | object | verdict |
|---|---|---|
| A11-01 | CE uniform positivity | **REFUTED as uniform mechanism (CE valid pointwise)**; uniform n≥2 negative; no gap counterexample |
| A11-02 | H2 / exponential collision / R2 reductions | **VALID REDUCTIONS/Sufficient target**; unproved; R2 dominated by H2 |
| A11-03 | n=2 exact KKT at three s | **VALID EXACT LOCAL KKT + strict SOSC**; not global; w1 raw JSON two report bugs |
| A11-04 | w5 rational PSD+N all-window lower bound | **VALID RIGOROUS LOWER** `m2≥.0908519569864053`; too weak for global |
| A11-05 | n=2 global K1/DNN/SOS/B&B status | **OPEN / honest negative** with DNN-table/solver flags; no global certificate |
| A11-06 | entropy-gap proof status | **OPEN / honest negative**; no proof/no counterexample; CE insufficient |
| A11-07 | multistart/orbit/translation structure | **VALID FINITE STRUCTURE/SEARCH**; finite, not global proof |
| A11-08 | Pod A root/docs/overclaim | **VALID DOC AUDIT**; honest/open; flagged w1 JSON and DNN shorthand; no material overclaim |
| A11-09 | Pod A overall | **OPEN / HONEST NEGATIVE**; no global n2/entropy-gap proof; no Θ bound |
| S11-01 | Pod S CE corroboration | **PRIOR/CORROBORATION VALID**; CE insufficient; no proof/counterexample |
| ALL11-01 | FINAL | **OPEN / EXPLICIT NO COMPLETE PROOF OF Θ(C7); CE positivity refuted; n2 global open; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| CE at uniform u1 global minimizers | PASS independent: Λ `.5260475418008435`; CE n1 `+.3820198910`, n2 `−.0868324511`, n3 `−.5902503553`; actual gaps `.7466482615n>0`; matches w3/Pod S | `outputs/audit_ce_uniform.out` |
| n2 exact KKT | PASS: all p sum1/min>0; exact support residual `0`; energy=m; dual slacks positive exact; true tangent eig min `.124271482/.109743941/.096264535>0`; w1 JSON bugs exposed | `outputs/audit_n2_kkt.out` |
| w5 exact rational PSD+N bound | PASS: s0<u1; Wint rank24; N≥0 exact min0; identity exact; `m_rat=.0908519569864053`, θ^-2 `.09085197228222658`, loss `−1.52958e-8`; global not proved | `outputs/audit_n2_rational_bound.out` |

## 2. Audit conclusions
1. **CE identity is valid; CE uniform positivity is false**—not a counterexample to the entropy gap (actual gaps positive), but a decisive obstruction to that proof route. H2/exponential-collision remains a sufficient unproved target.
2. **n2 exact candidates are genuine strict local KKT minima**, not global certified; new rational lower bound is rigorous and useful but far below candidates; K1 only `.60` exact rational; DNN/K1 `.56/.58` floating only.
3. **w1 raw JSON errors** (bogus residual, mislabeled tangent min) do not infect root/w2/w5 claims; root uses true values; recommended fix.
4. **DNN table shorthand** in root §0 should not be read as rigorous solver values; §1/w5 are correct.
5. **No complete proof, no certified counterexample, no unconditional Θ, corridor unchanged, H3/closure unchanged.**

## 3. Coverage
Polled phase11 dirs 16:28–16:35 EST. Pod A root PHASE11_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS, lead, w1–w5 outputs/READMEs/scripts read. Pod S PHASE11_RESULTS + lead CE check read. Independent receipts recomputed from raw rational/support/certificate data. Anything later not audited.
