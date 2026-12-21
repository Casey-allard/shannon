# c7-v-w4 — Phase-18 audit: R_full validity correction, R_J/R_full direct searches, Q_H² carried

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-125`
**Window:** 2026-12-21 17:54–17:58 EST. Write scope: `runs/phase18/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`C18-01`, `E18-01..02`, `S18-01..02`, `ALL18-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited phase-18 material.** A **major correction**: `R_full` **is a valid lower bound `R_full≤H−L`**; my Phase-17 audit repeated Pod E’s then-root mislabeling it empirical/not valid — **that was wrong and is corrected here**. `R_J` (valid Jensen intermediate `≤R2`) and `R_full` are positive at all tested points, minimum **`.0812512111` at H u1**, with no negative/lower point found; **no uniform proof**; no certified counterexample. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods E/S/V only; Pod E/S roots absent at cutoff.

### C18-01 — R_full validity and sign correction (independently verified)
`R_full:=−ln C_full−target`, `C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²` (full-row collision, **not E[Z]**).
- **Proof `R_full≤H−L`:** `H(Y|X)=Σ_x p_x H(K_x) ≥ Σ_x p_x[−ln C_x]` (Shannon≥Rényi-2 for row `K_x`) `≥ −ln(Σ_x p_x C_x)` (Jensen) `= −ln C_full`; subtract target. Valid.
- **`R_full` and `R2` are NOT ordered in general.** Earlier arbitrary-joint `q=(.9,.05,.05)`, `c=(.9,.5,.5)`: `E lnZ=−.36870635`, `lnC_full=−.31265806`; `E lnZ−ln C_full=−.05604829` ⇒ `R2−R_full=+.05604829` (`R2>Rfull`), **not** a refutation of `Rfull≤R2`; sign was reversed. My `audit_rfull_valid.out` recomputes p1,p2,H,Hs.6,uniform: `Rfull=.20499990,.26091468,.08125121,.16662106,.70359941/1.40719882/2.11079823`, all `≤H−L` gaps; `Rfull=RJ` p1/H/uniform, p2 `Rfull=.260915>RJ=.234697`; `Rfull<R2` all tested though not ordered generally. **Phase-17 root/audit correction acknowledged.**
- Hierarchies valid: `R_rep≤R2≤R_phi≤H−L`, `R_J≤R2≤H−L`, `R_full≤H−L`. `R_J,R_full` tensor-additive.

### E18-01/E18-02 — direct R_J/R_full search (Pod E)
- **R_J:** positive all tested; min n1 p1 `.20499990` exact; n2 p2 `.23469653` (Rfull `.26091468`) vs random n2 vertices `.28–.49`; n3 H `.0812512111` min; SLSQP/starts from H_eps return near H; w4 192 rows n2/n3 vertices+mixtures, min at H t=0; e.g. H+p1³ t=.01 R_J `.101608`, t=.05 `.180545`; H+uniform t=.01 `.103200`, t=.05 `.191763`; n6 HxH `.16250242`; HxH+Hc/uniform t=.001 `.163888/.163222`, t=.01 `.176515/.169894`, t=.05 `.203830 >H×H`; no negative. Tensor additive `H^m=m·.08125121`.
- **R_full:** positive all tested; min H `.0812512111`; p1 `.20499990`; p2 `.26091468`; p1⊗p2 `.46591458`; p2² `.52182935`; p1⁴ `.81999961`; uniform `.70359941/1.40719882/2.11079823`; S62 `.24157123`; S65 `.25948500`; p* `.23834819`; S20 `.21028498`; H×H `.16250242`; n6 HxH+uniform t=.001 `.16322234`, t=.01 `.16989428`, t=.05 `.20383045`; HxH+Hc t=.001 `.16388806`, t=.01 `.17651492`; n2/n3 random vertices/mixtures all above p2/H; no `R_full≤0`. Additive products. No uniform proof; no counterexample.

### S18-01/S18-02 — Pod S independent optimization + audit
- **H remains sampled min:** SLSQP from H_eps1e-2 for R_J returns `.081251211036` (5e-11 below H—numerical optimizer tolerance, not new point), R_full `.081251211089`; H_eps1e-3 R_J `.081251211107`; random 12 LP vertices min R_J `.48490059`, Rfull `.41243504`; H→vertices slopes positive; H→uniform slopes R_J `2.19117`, Rfull `1.18632`.
- **Rays:** w4 uniform ray t=1e-5..1 R_J/Rfull increase from `.081251` to `2.110798`; slopes at H R_J `2.19117`, Rfull `1.18632`; H×H product ray 2× (`4.38234`,`2.37263`); R_J/Rfull finite, no φ kink barrier.
- **w3:** 12 random P3 vertices R_J `.50921–.60813`, Rfull `.47428–.56082`; 60 mixtures min R_J `.57580`, Rfull `.49898`; coset lines min endpoints H; n2 random vertices R_J `.2804–.4173`, Rfull `.2683–.3778 >p2`; n6 HxH `.162502`, HxH+HgHh mixes R_J `.944454`; all positive.
- **w5 independent audit PASS:** H Rφ `.152490663`, R2/RJ/Rfull `.081251211`, target `.450037047`, gap `.294034635`; p1 `.204999903`; p2 R_J `.234696531`, Rfull `.260914676`, R2 `.311468746`, gap `.448010488`; H×H `.162502422`; Rfull−RJ p2 `+.026220`; all positive, discrepancies[].
- **No negative/lower point; finite/numeric; H local min along sampled directions; no global proof; no counterexample.**

### Docs / Q_H²
- Pod E and Pod S `PHASE18_RESULTS` absent at cutoff17:56; brief/worker outputs present and honest finite/no-proof labels; w5 PASS. No Pod A/L. No Q_H² updates; carried phase14/15 product225 best, `α(G²)∈[225,299]` open, θ′ no improvement, no theta-tightness; `α(C7⁴)=108` never upper; no Θ.

### Verdict table
| id | object | verdict |
|---|---|---|
| C18-01 | R_full validity/sign correction | **VALID CORRECTION**: R_full≤H−L valid; Rfull/R2 unordered; prior audit/root mislabel acknowledged; no uniform proof |
| E18-01 | direct R_J search | **VALID FINITE NEGATIVE**: min H `.0812512111`; no RJ≤0/lower point; n6 mixtures above H×H; unproved |
| E18-02 | direct R_full search | **VALID FINITE NEGATIVE**: min H `.0812512111`; no Rfull≤0; mixtures above H×H; unproved |
| S18-01 | Pod S R_J/R_full optimization | **VALID FINITE NEGATIVE**: H sampled min; all rays/vertices/mixtures above H; SLSQP 5e-11 numerical; no global proof |
| S18-02 | Pod S w5 audit/docs/Q_H² carried | **VALID AUDIT**: w5 PASS; no negative; roots absent cutoff; worker docs honest; no Q_H²/Θ overclaim |
| ALL18-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); R_full valid correction; R_J/R_full positive min H .08125121, no negative; uniform proof absent; no Θ bound** |

## 1. Independent receipt (`outputs/audit_rfull_valid.out`)
R_full rows p1 `.2049999034` (gap `.3283758972`), p2 `.2609146756` (gap `.4480104880`), H `.0812512111` (gap `.2940346354`), Hs.6 `.1666210574` (gap `.3590720685`), uniform `.7035994108/1.4071988216/2.1107982324` (gaps `.7466482615n`); all `R_full≤H−L`. Arbitrary joint: `E lnZ−ln C_full=−.0560482894`, `R2−R_full=+.0560482894`; sign corrected. Proof line `H(K_x)≥−lnC_x`, Jensen `E[−lnC_x]≥−lnE[C_x]`.

## 2. Audit conclusions
1. **Correction acknowledged:** `R_full` is a valid lower bound on `H−L`; my Phase17 audit accepted an incorrect root label. `R_full`/`R2` unordered; sign example corrected. Valid target.
2. **Both R_J and R_full positive all tested; min H `.0812512111`; no negative/lower point; n6 H×H best vs tested mixtures; no uniform proof or counterexample.**
3. **Pod S independent optimization agrees; SLSQP tiny −5e-11 is numerical tolerance; no global proof.** w5 PASS.
4. **No Q_H² update; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged; no material overclaim; roots absent cutoff.**

## 3. Coverage
Polled phase18 dirs 17:54–17:58 EST. Pod E brief/w1–w5 outputs; Pod S lead/w1–w5 outputs; no Pod A/L. Anything later not audited.
