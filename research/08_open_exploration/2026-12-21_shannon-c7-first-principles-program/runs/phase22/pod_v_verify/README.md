# Pod V — Phase 22: R_J/Q claims audit (goal round 21)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 22 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-136 (`solve-p22-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5`. Write scope: `runs/phase22/pod_v_verify/` only.

## Answer

**No complete proof of the Shannon capacity of C7 / no Theta(C7) upper bound exists in the audited Phase-22 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-22 ledger: **29 entries, 0 solution claims** (w2 final7 integrated).

Key audited outcomes:
- **R_J positive all wider tests; no negative/below-H counterexample; no uniform proof.** Pod E w2 449 points any_RJ≤0 False/min H `.0812512111`; n2 min `.19217031` s=.6 (>H); n3 min H; nonproduct n6 λ=.8 R_J `.51496632`; Pod E w1 current n2 best p2 `.2346965315` (earlier transient `+.09461820` overwritten; w2 final audit says do not cite); w2 449 points min H `.0812512111`. H remains sampled min.
- **New valid mean-Taylor bound B2≤R_J:** z_i=1−E C_i; `B1:=Σz−target≤B2:=Σ(z+z²/2)−target≤R_J≤R2≤H−L`. B1 linear fails H `−.037884/H×H−.075768`. **B2 positive all tested min H `+.0470507426`**; H×H `.094101485`, Hdef `.113497399`, p2 `.226114669`, p* `.249404615`, uniform n3 `1.590374`, p1⁶ `1.167171`. Mean-only curvature term, not variance. No uniform proof: pointwise fails p>p*≈.75187 and deterministic rows; H levels i=2,3 each target share `.150012` negative; KKT/potential compensation lemma missing.
- **Variance correction:** `K2=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target` valid **only for R2, NOT R_J**. K2>R_J many rows: p1 `.22021687>.20499990`, p2 `.26564849>.23469653`, p1³ `.66065062>.61499971`, S62 `.25064383>.21074461`, p* `.30160893>.25273391`, p1⊗p2 `.48586537>.43969643`, S20 `.22788256>.19338871`; counts w1 12/16,w5 9/15,w4 9/15,w2 9/14. w5 stale boilerplate and w4 p1^6 R2_from_moments artifact flagged in ledger; root doesn't use them. K2≤R2 all; K2≤R_J only Var=0. H Var=0 variance cannot rescue worst. K2>R_J is not a counterexample to R_J; no negative R_J/B2/K2.
- **Q_C0* search no Q<0/R_full≤0/below-H:** known H min `.002224737470` at C0* `.404881748688` (or tie H/p_outer `.002224761133` at w3 `.404881769889`); H×H `.150591726`; uniform3 `.856718409`; p1 `.013350`,p2 `.161684`,p1³ `.607571`,p1⊗p2 `.463269`. 134 P3 LP vertices min H;100 mixtures min H;60 rays min `.002429727`;780 products positive lowest `.039891621`; K-second mixes positive; w3 200 low-point mixtures min `.05629744>H`; random LP vertices `.40565`; reweighted `.38060`.
- **Structured P6 hyperplanes:** 8 allowed patterns (w2 19608 lines→29 orbits→8; w3 direct D6=729; w4 exact), Z=12.6035613368, all positive: p_outer `(0,2,2,2)` L `.002224811` ties/near H, next `(0,1,2,3)` `.017458537`; values C_full/R_full/L in ledger. Finite family only.
- **SLSQP giant negatives invalid:** status4/8, p_min hugely negative, diverged negative-mass runs filtered; `negative_found=False`; near-H p_min−1.12e−13 tolerance not counterexample.
- **Phase21 Handelman carried:** full586 numerically infeasible,Farkas raw/rounded verified, but error bounds epsq~1.13e−5,epsA~1.09e−11,||y||1~108 comparable to margins⇒float64 numerical obstruction only, no exact rational/interval certificate; NOT Q<0/NOT Q≥0 proof; restricted41 off-simplex/lead300 status4 invalid; no SOS/PSD/Gram/degree4.
- **Status:** Pod E/S roots complete18:25; all five Pod V submissions complete/integrated (w2 final7); Pod V no pycache. **No θ-tightness/Θ(C₇) bound; NO complete proof.**

Deliverables: `PHASE22_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`.
