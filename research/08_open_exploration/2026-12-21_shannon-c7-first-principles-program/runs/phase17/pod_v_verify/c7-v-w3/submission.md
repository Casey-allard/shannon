# c7-v-w3 — Phase-17 independent adversarial audit: n6 non-product R_phi/R2 all above H×H; R_J valid but unproved; R_full not a valid bound; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-122`
**Write scope:** `runs/phase17/pod_v_verify/c7-v-w3/` only; phase0–16 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)`/theta-tightness after Phase 17; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase17 dirs are `pod_s_spectral`, `pod_e_entropy`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod E root `PHASE17_RESULTS` present; **Pod S root `PHASE17_RESULTS`/README absent at close**—worker READMEs/outputs only.
>
> ## n6 non-product R_phi/R2 — all evaluated points above H×H, no counterexample
> - **Baseline H×H:** Rphi **`.3049813259076`**, R2 **`.1625024221773`**, target `.9000740940114`, support2401; matches 2H.
> - **w1 coset mixes** (support4753/4802): t=.5 Rphi `1.086573`, R2 `.916790`; t=.9/.1 Rphi `.622491`, R2 `.398152` — all > baseline.
> - **w2 QxH direction(1,2,4)** (support4459): t=.1 Rphi `.570842`, R2 `.353864`; t=.5 `.955650/.781306`; QxQ t=.5 `1.086573/.916790`.
> - **w3 exact n6 scans:** baseline + 3 nonproduct mixes t=.5 Rphi `1.086573–1.201246`, R2 `.916790–1.029190`.
> - **Outer `p_outer` uniform on H6=ker(1,2,3,1,2,3), support16807, non-product feasible P6:** t=.001 Rphi **`.312993`**, R2 **`.165283`**; t=.01 `.365360/.190331`; t=.1 `.710510/.442205`; t=.5 `1.776282/1.511383`; t=1 `2.460887/2.301911`; all strictly above baseline and positive; slopes at t=.001→0 **Rphi≈8.0118, R2≈2.7807** positive.
> - **No point below H×H and no Rphi≤0/R2≤0 found.** Samples only; **no exhaustive search, no global lower bound beyond H×H, no counterexample**. w5 evaluator independently matches H×H and p1⊗6, sparse=dense, mixtures increase; PASS.
>
> ## Structure / barrier / Hessian — valid theory, no global proof
> - P6: rank W6=**15625**, affine/tangent dim **102024**, support H×H=2401, outside115248, **H×H is a vertex**; product tangent dim **436** (218+218), nonproduct complement **101588**.
> - `p_outer∈P6` verified: H6 coset weight sums equal, m=theta^-6=.0007498995262; z=p_outer−p0 feasible nonproduct.
> - At H×H deterministic levels i=1,2,4,5 have C_i=1. Near C=1, φ(C) has derivative −∞ wrt C; minimizer one large atom + six small gives `φ(1−ε)=(ε/2)(1+ln(12/ε))+O(ε²lnε)` (w4 writes ln(2/ε); leading `(ε/2)ln(1/ε)` divergence and positive slope same). Generic outside mass gives ε_i(t)=a_i t+O(t²),a_i>0 ⇒ **right derivative Rphi→+∞ positive barrier**, not descent; Rphi not C² at H×H, **no finite Hessian**.
> - R2 deterministic levels derivative `−C_i'(0)≥0`; non-deterministic levels i=0,3 open in w4. w1 numerically computes outer R2 slopes finite positive (`~2.78` at t=.001); R2 strictly increases at all sampled t. No counterexample/descent.
> - Interior `.99H+.01uniform` Hessian is strongly indefinite (Phase16); raw tangent steps with p<0 invalid; naive convexity/positive-Hessian proof fails. **H×H only local along tested feasible directions; no global certification.**
>
> ## Pod E new valid bound `R_J` — valid, positive tested, uniformly unproved
> - Per-level Jensen: `E[−ln C_i]≥−ln E C_i` ⇒ **`R_J:=Σ−ln(E C_i)−target ≤ R2`**. Hierarchy `R_rep≤R2≤Rphi≤H−L` plus `R_J≤R2`; **`R_J` not comparable to `R_rep`**: p2 `R_J .234697<R_rep .253558`; p* `R_J .252734>R_rep .228225`; H/p1/uniform equal.
> - All four bounds positive at all tested points; **min `R_J=.08125121108865` at H n3 u1** (same as R2/R_rep). Values: p1 `.20499990`, p2 `.23469653`, p1² `.40999981`, p1³ `.61499971`, p1⊗p2 `.43969643`, H s=.6 `.16662106`, S62 `.21074534`, S65 `.23244166`, p* `.25273419`, S20 `.19338871`, BranchA `.20850467`, uniform n1/2/3 `.70359941/1.40719882/2.11079823`. w2 53 points no negative; w1 32/w4 22/w5 19; my `audit_p17_receipts.py` recomputes and checks.
> - **No uniform proof** `R_J≥c n` / `R2≥c n` / `Rphi≥c n`; no induction potential. Per-level deltas negative at some rows (H levels2,3 each `−.150012`; S62 last `−.00838`; S65 last `−.01279`; etc); prefix sums positive only empirically; grouped H levels2+3 `−.300024` negative — no termwise/grouped proof.
>
> ## `R_full` and induction claims — R_full NOT a valid bound
> - `R_full:=−ln C_full−target` with `C_full=m^{-2}Σp_xp_y²W²` (Phase16 full-row candidate) is positive at tested points and aggregate `R_full≤R2` held32 candidate rows, **but per-x inequality fails at p2 for 11/21 x** (e.g. x=4 `.9101<.9889`; x=17 `.9986<1.0234`; x=44 `.7876<.8483`; x=48 `1.4846<1.5259`). w3 arbitrary-joint counterexample `q1=(.9,.05,.05), c2=(.9,.5,.5), C1=.815` gives `E lnZ−ln C_full=−.056048` (fails). **Treat R_full as unproved candidate only, not a lower bound.**
> - No induction/coordinate-chain proof found: slicing, chain rule, per-coordinate/prefix potentials, KKT residual (~1e−16 on/off support), tensor additivity all fail to give uniform lower bound; KKT gives no lower bound on collision; tensor helps only products, nonlinear vertices p2/S62/S65 exist. No certified-global counterexample to valid R_J/R2/Rphi.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P17-S1 | n6 nonproduct Rphi/R2 evaluations | **VALID NEGATIVE SAMPLES.** H×H baseline .304981326/.162502422; coset/QxH/H_g⊗H_h/outer p_outer mixtures all above baseline/positive; outer t.001 .312993/.165283, t1 2.460887/2.301911, positive slopes; no descent/counterexample; sample only/no global proof. |
| P17-S2 | structure/barrier/Hessian | **VALID THEORY/NO GLOBAL PROOF.** P6 rank15625 dim102024, H×H vertex, product tangent436/nonproduct101588; H6 p_outer support16807 in P6 verified; Rphi near C=1 ~(ε/2)ln(1/ε)+positive ⇒ right derivative +∞ positive barrier, not C²/no finite Hessian; R2 w4 open, w1 numerical finite positive slopes; interior Hessian indefinite; no convexity/global cert. |
| P17-E1 | R_J valid Jensen bound | **VALID BOUND/UNIFORM OPEN.** R_J≤R2 via per-level Jensen; positive all tested min H .081251211; hierarchy R_rep≤R2≤Rphi plus RJ≤R2; RJ vs R_rep not comparable (p2 RJ<Rrep,p* RJ>Rrep); no negative/proof/induction; individual deltas negative some rows but prefix sums positive empirical. |
| P17-E2 | R_full/induction | **R_full NOT VALID BOUND/INDUCTION OPEN.** Per-x inequality fails p2 11/21; arbitrary-joint counterexample w3 E lnZ−ln Cfull −.056048; no KKT/potential/induction proof; no certified global counterexample to R_J/R2/Rphi. |
| P17-S3 | Pod L/Theta | **Pod L ABSENT; Pod S root absent; NO Θ(C7) PROOF.** no uniform R_J/R2/Rphi; no theta-tightness; no finite-only Θ; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p17_receipts.{json,out}` — recompute R_J from E C_i levels; check positivity/Jensen/hierarchy; R_J vs R_rep; all n6 nonproduct values vs baseline; p_outer slopes.
- `outputs/phase17_pods_poll.log`; inherited receipts.
- Pod S w1 `01_n6_mixtures.json`/`02_outer_mixture.json`/summary, w2 `01_hxh_q_mixtures.json`, w3 `01_scan_n6.json`/README, w4 `01_n6_structure.json`/README, w5 `sparse_audit.json`/README/verify.
- Pod E `PHASE17_RESULTS.md`, w1 `rj_bound`, w2 `01_rj_search.json`, w3 `01_RJ_analysis.json`/`02_Rfull_check`, w4 `rj_analysis.json`, w5 `ptc_phase17_report`/members READMEs.

## 3. Errata / scope notes
1. **n6 nonproduct all above baseline:** H×H .304981326/.162502422; outer p_outer t.001 .312993/.165283, t1 2.460887/2.301911; coset/QxH/H_g⊗H_h mixes higher; no below-baseline/negative point found; sample only; Pod S root absent at close.
2. **Barrier/Hessian:** Rphi φ(1−ε)~ (ε/2)ln(1/ε)+positive linear (constant ln12 vs w4 ln2 only subleading; same +∞ positive slope); Rphi not C² at H×H, no finite Hessian; R2 outer slope w4 uncomputed but w1 finite positive ~2.78; interior Hessian indefinite; raw invalid tangent steps not counterexample; no global proof.
3. **R_J:** valid per-level Jensen intermediate; positive all tested min H .081251211; not comparable to R_rep (p2 RJ<Rrep; p* RJ>Rrep); no uniform/induction proof; per-level deltas negative at H late/S62/S65 etc; prefix sums positive empirical only.
4. **R_full:** per-x inequality fails p2 11/21; arbitrary-joint counterexample w3 gives E lnZ−ln Cfull −.056048; unproved/not valid bound; do not cite as lower bound.
5. **No Theta(C7)/theta-tightness proof; corridor unchanged;** α(C7^4)=108 never upper (authority108≤α≤112,Lean114); exact α(Q²)=21 old Q_H finite carried; Pod L absent.

## 4. Bottom line
Phase17 Pod S n6 nonproduct evaluations all exceed H×H baseline and positive (coset/QxH/H_g⊗H_h/outer p_outer; p_outer t.001 Rphi .312993/R2 .165283, t1 2.460887/2.301911); no descent/counterexample; H×H vertex, Rphi +∞ positive barrier at deterministic levels, R2 finite positive slopes, Hessians nonexistent/indefinite; no global proof. Pod E R_J valid Jensen intermediate positive min H .081251211, not comparable R_rep, no negative/proof; R_full unproved and per-x/arbitrary-joint false; no induction potential. Pod L absent; no Θ(C7) proof; corridor unchanged.
