# POD_REPORT — Pod V: Phase-4 independent audit and synthesis

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 4**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster; tree-6be26c8968d658d3; **shared task-71**.
- Generated (UTC): 2026-12-21T19:52:11+00:00. Companions: `POD_REPORT.json`, `PHASE4_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`.

## 0. Answer: does any complete proof exist?

**NO.** Pod V independently audited Phase-4 results from Pods L, T, A, S, E (with worker receipts). No complete proof of `Theta(C7)<theta`, `Theta(Q_H)=theta(Q_H)`, any strict multiplicative upper bound below `theta(Q_H)`, `Q(T)=3`/`Q~(T)<theta`, or all-n TRMI(1/8) exists. **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-4 ledger: **46 entries, 0 solution claims**; classes: `CONDITIONAL`=8, `OPEN`=5, `OTHER`=2, `OVERCLAIM`=4, `PRIOR_ART`=3, `PROVED_FRAGMENT`=8, `REFUTED`=2, `VALID_FRAGMENT`=14.

## 1. Phase-4 results by pod

### QH

- **alpha_Q:** 4 exact; omega=8; 1379 maximal cliques (49 size8+1330 size7); exact theta(Q)=theta(C7)^3/7=-35+98y-42y^2 Q(y) all8; theta(Q^2)=theta(Q)^2=27.214530150240957; theta'=Delsarte=theta
- **alpha_Q2:** rigorous 21<=alpha(Q_H^2)<=22; exact OPEN {21,22}; alpha(G') in [20,21]; upper22 chain: row-fibre ILP optimum23 -> any size23 solution 0/1 (m_x>=2 max22; 49 MILPs) -> unique Aut(Q) orbit of 147 supports (all-147 no-good cuts INFEASIBLE) -> homomorphism Q[S0]->complement(Q) UNSAT (w1 nodes23, w2 two reps nodes1128, w5 nodes173, w3 MAC; Q[S0] 23v128e triangles204 K4s101); no 22-set found
- **lower21:** Phase3 verified 21-set zero conflicts; lift1029 words C7^6 zero conflicts rate3.1773805236628263; Q^3 84-set rate4.379519; all-n Theta(Q)>=sqrt21=4.582575694956
- **theta_tightness:** OPEN; no all-n family approaching theta(Q); no strict multiplicative upper bound below theta(Q); theta(G') unsolved (order-72 isotypic bases 27 irreps/1672 cols, 6759 edge orbits; barrier stalled); fractional Haemers only sqrt21<=Theta(Q)<=H_f<=6.125
- **implication:** ONE-WAY only Theta(Q)=theta(Q)=>Theta(C7)=theta(C7); contrapositive Theta(C7)<theta=>Theta(Q)<=Theta(C7)^3/7<theta(Q); converse NOT proved
- **Delsarte_integer:** M=27 timed out (60/240s, no infeasibility); M=26 feasible necessary only; w2 true min Fourier +0.085805>=0 sum325 (lead -25.83 sign/index bug); no bound
- **finite_defect:** delta2>=0.19160831, phi2>=0.00421115 finite only; no Theta upper bound from alpha(Q^2)<=22 (alpha supermultiplicative)

### T

- **new_exact_seals:** FOUR hard 77-escape tensors E77_9_rank(7,7,7)_sz33, E77_20_rank(7,7,6)_sz34, E77_8_rank(7,7,6)_sz34, E77_30_rank(7,7,6)_sz34: full 64-equation Krawczyk64 exact-rational interval audits w3 (R=1e-10 margins 9.56e-11,9.99e-11,9.985e-11,9.992e-11) and w1 (R=1e-6 margins 3.0577e-7,3.5807e-7,4.4471e-7,4.7876e-9) => real (A⊗B⊗C)T=D4 => Q(T)>=4 over R/C => H(T)>=Q~(T)>=Q(T)>=4>theta for every admissible H
- **P3_exact:** 9 exact certs: coordinate W P3rec0,1,5,7,12,14; persisted exact block A=B maps P3rec2/3/4; remaining hard P3 rec6,8,9,10,11,13,15 and O34 F567 numeric only; 11 hard77 numeric only (E77_0,2,6,7,10,11,13,16,17,24,28)
- **threshold:** min coordinate-blocking set 7; every sound P3/77 tensor with <=6 nonzero offdiag triples (support<=13) coordinate-sealed => Q(T)>=4 all-T; sharp at7 (O7)
- **open:** no Q(T)=3, no Q~(T)<theta, no H(T)<theta, no new spectral point; Q~>=7/2 open; Krawczyk audits computer-assisted not proof-assistant formalized

### A

- **block_identity_Schatten_lemma:** PROVED (w4 Theorem 4.1-4.4): Rotfel'd-Thompson singular-value subadditivity + phase-averaging pinching ||E(M)||_p^p<=n^{1-p}||M||_p^p (0<p<=1) => for M with d x d diagonal blocks I_d, E(M)=I_nd, nd<=n^{1-p}||M||_p^p => ||M||_p^p>=d n^p; hence G_p(G)>=n^p for 0<p<=1 (n^p conjecture resolved TRUE for p<=1; p>=1 G_p=n). Proof algebra independently checked by lead; w4 numerical sanity (30000 pairs/subadditivity; 4000 matrices/pinching) 0 violations, w5 rerun identical. Not proof-assistant formalized.
- **G_p_C7:** G_p(C7)>=7^p for p<=1, >=theta(C7) for p>=ln(theta)/ln7=0.6162986961; G_p(C7) lower max(7^p,3.2588407547461085), upper 3.5*2^p; best explicit N7 3.5*2^p>theta; remaining OPEN p<0.6162986961; G_p>=H_f=3.5 open; no subtheta witness
- **QH_probes:** G_p(Q_H) best explicit 6.398402 (d3 cover19)>theta(Q); d3 M not persisted; box r_+(Q_H)<=5 strict rank5 witness (max nonedge -0.0590997), r_+ in [3,5], Phi_box in [4,6]>theta(Q), no strict bound; no valid fractional Haemers rank<=5; lead r7/r8 success contradicted by persisted matrices; H_f(Q_H) unknown>=sqrt21
- **n_p_status:** 0<p<=1 PROVED TRUE (w4); p>=1 G_p=n; prior phase2/3 open status superseded

### S

- **status:** no new all-graph monotone multiplicative functional/closure below theta(Q); finite local relaxations separate Q: Lasserre-2 rho2(Q)=4=alpha(Q) (4<=rho2(Q)<=4.00657<theta(Q)); VSC(Q)=5.07863647 CLARABEL/5.07863466 SCS <theta(Q) gap.1381; finite-level only
- **conditional:** if H3 rho2(G box H)<=C rho2(G)rho2(H) with C<theta(Q)/4=1.3041886882 (e.g. C=5/4) then F2(Q)<=4C<=5<theta(Q); H3 OPEN; observed sup ratio1.25; C5^2 forces C>=5/4; even granting H3 separates Q only, not C7
- **other:** no translation-invariant rank<=4 PSD box witness; monomial candidates F(Q)=sqrt21 invalid; no new valid spectral point; root PHASE4_RESULTS stale interval [21,23] must update [21,22]

### E

- **status:** TRMI(1/8) only, EOH out of scope; no all-n proof, no certified-global counterexample inside window
- **exact:** K1 n=2 exact rational lower bound replay PASS m_K1>=92765173/1000000000=.092765173 < m2=143104/1534511 (gap .000491897); K1 n3 incomplete; KKT-MILP timeouts; no global cert; p* global open
- **RENYI:** Endpoint-MGF sufficient form of RENYI(3/2) derived: M_b<=e^{4H(p)} m_n(s)^{9/2}; unproved all-n; RENYI window min1.1532028558 at p*, S62 1.0043896190, S65 1.0819886889; crystals fail; boundary n2 RENYI root .658651284 vs TRMI .659498566, n3 RENYI ~.6151 vs TRMI .61547246; TRMI(1/8)/RENYI(3/2) open; EOH not revived; weighted-C5 not revived
- **root:** Pod E root PHASE4_RESULTS/POD_REPORT absent at final snapshot; worker submissions present

## 2. Adversarial corrections and superseded claims

- Pod T w2 phase4 block-partition scan INVALID (eval_M loops over 0/1 row vectors not vertex lists; false negatives); direct counterexamples P3rec2/3/4 exact block maps; root PHASE4_RESULTS item6 repeats invalid negative and MUST be removed; coordinate screen/LS residuals valid.
- Pod T root statuses E77_8/E77_30 should be ACCEPTED (w1/w3 exact rational Krawczyk64 audits; all four E77_9/20/8/30 sealed Q>=4); remaining11 hard77 numeric.
- Pod S PHASE4_RESULTS states alpha(Q^2) in [21,23] STALE -> update [21,22], alpha(G') in[20,21].
- w1 qh_rowlp earlier lp_bound=23 was ILP value (true LP24.5) mislabel; w1 partial support enumeration 78/orbit78 incomplete (true one orbit147).
- Lead Delsarte parity M26 min_fourier=-25.83 sign/index bug; w2 true min +0.085805>=0 sum325; M27 timeout no infeasibility; necessary only.
- Pod A lead qh_minrank_factor_search r7/r8 success contradicted by persisted matrices (nonedge max1.137/1.146, success_approx false; stale JSON/reporting bug; do not cite); w1 F2 rank formula minrank1 bug; w1 Fourier nuclear rank/d=49 not H_f; w1 log values residual norms not bounds.
- w4 G_p(Q_H) d3 best6.398402 M not persisted (reproducibility gap; still >theta).
- w5 flag w4 block lemma overclaim/no proof was based on pre-14:47 files; w4 README/submission proof exists 14:47:23 and lead algebra audit accepts PROVED_FRAGMENT (classical Rotfel'd-Thompson + pinching; not proof-assistant formalized). w5 ledger P4-PINCHING-NP entry remains stale OPEN; superseded by P4-RESULT-A.
- w4 candidate S4-01 says Pod S absent — based on earlier snapshot; Pod S PHASE4_RESULTS/README/POD_REPORT/BLOCKER/LEDGER/ROSTER present by final; Pod E root report still absent at final (worker submissions present).
- Hygiene: Pod A worker c7-a-w5 created __pycache__ qh_core.cpython-315.pyc at 14:41:23 (reported); no Pod V pycache.
- n^p conjecture now PROVED true for 0<p<=1 (w4 Theorem 4.4); w5 earlier open status superseded. G_p(C7)>=theta only for p>=0.6162986961; small p and G_p>=H_f open.
- Finite local relaxations rho2(Q)=4, VSC(Q)<theta(Q) are NOT all-n bounds; conditional F2(Q)<theta(Q) requires H3 C<1.3041886882; one-way implication only (no iff); lead exact alpha=24 MILP retraction carried; alpha(Q^2) in {21,22} exact open.

## 3. Worker deliverables

- `c7-v-w1`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=0
- `c7-v-w2`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=6
- `c7-v-w3`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=7
- `c7-v-w4`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=17
- `c7-v-w5`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=7

## 4. Pod root files present at final snapshot (Phase 4)

- `pod_s_spectral`: `BLOCKER.md`, `LEDGER.md`, `PHASE4_RESULTS.md`, `POD_REPORT.json`, `POD_REPORT.md`, `README.md`, `ROSTER.json`
- `pod_t_tensor`: `BLOCKER.md`, `COMMON_BRIEF_P4.md`, `LEDGER.md`, `PHASE4_RESULTS.md`, `ROSTER.json`
- `pod_l_lower`: `BLOCKER.md`, `LEDGER.md`, `PHASE4_RESULTS.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`
- `pod_e_entropy`: `PHASE4_BRIEF.md`, `PHASE4_RESULTS.md`
- `pod_a_algebraic`: `PHASE4_BLOCKER.md`, `PHASE4_LEDGER.md`, `PHASE4_RESULTS.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`, `STATUS.md`

## 5. Open obligations
- Q_H: exact alpha(Q^2) in {21,22}; no 22-set; theta-tightness open; no strict multiplicative upper bound below theta(Q); theta(G') unsolved; fractional Haemers H_f(Q_H) unknown.
- T: 11 hard77 + 7 hard P3 + F567 O34 numeric only; no Q=3/Q~<theta/Q~>=7/2/H<theta.
- A: G_p(C7)>=theta unproved for p<0.6162986961; G_p>=H_f=3.5 open; no G_p/fractional-Haemers witness below theta.
- S: H3 open; F2(Q)<=C rho2(Q)<theta(Q) conditional only (C<1.3041886882). E: TRMI(1/8)/RENYI(3/2)/Endpoint-MGF unproved; no global cert/counterexample.

