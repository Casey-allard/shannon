# c7-v-w4 — Phase-7 independent audit: weak-TRMI(beta), uniform beta, linear hit-property codes, closure; Pod S (Pod A absent)

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-87`
**Window:** 2026-12-21 15:39–15:48 EST. Write scope: `runs/phase7/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 10 candidates (`S7-01..S7-09`, `ALL7-01`).

## 0. FINAL ANSWER

**No complete proof exists in the audited phase-7 Pod S material.** No positive uniform
`beta>0` is proved for all global minimizers on the window; **no counterexample to all
`beta>0`** was found. The implication

> `TRMI(beta)` for some uniform `beta>0`, all `n`, all `s∈[u1,3/5]`, all **GLOBAL** minimizers
> `⇒ Theta(C7) < theta(C7)`

is a **valid conditional theorem** (verified in S7-01). Candidate `beta=1/16` is **proved only
on the u1 uniform-code global-minimizer subclass** via the Alon–Füredi coding theorem
(S7-02/S7-03); general weak-TRMI(1/16) remains OPEN. Known exact upper cap: the u1 hyperplane
counterexample has ratio `.093411091947`, so any universal `beta` must be ≤ that. **Linear
hit-property codes cannot drive the ratio to 0** (`k/n≤1/3`, `R≥.08172655709>1/16`; direct sums
attain `1/3` and constant `R=.093411091947`). No unconditional `Theta(C7)` bound; corridor
unchanged `3.2588407547461085 < Theta(C7) <= 3.3176672073940954`. H3 unchanged (universal C
open, no upper C; phase-6 rigorous lower bounds stand). Pod A phase7 directory absent.

### S7-01 — Weak-TRMI reduction (VALID CONDITIONAL THEOREM)

Assume `TRMI(beta)`: for all `n≥1`, all `s∈[u1,3/5]`, all global minimizers `p`,
`nΔ_n(s;p) ≥ beta I_q` (equiv. `R:=nΔ/I_q ≥ beta`). Then:
- `Δ≤F_s(Λ)=h_2(Λ)+Λln(2s)` (all-n reverse envelope);
  `I_q/n = Λln s + L_n/n ≥ L1(s) − Λln(1/s)` (`L_n/n≥L1` since `m_n≤m_1^n`);
- TRMI gives `G_s(Λ):=F_s(Λ)+βΛln(1/s) ≥ βL1(s)`;
- `G_s` strictly increasing on `[0,2s/(1+2s)]` (`G_s'≥βln(1/s)>0`), `G_s(0)=0<βL1(s)`,
  so any admissible `Λ≥x_β(s)>0`, the smallest root;
- phase-1 **R30-1** `log α_n/n = log θ − ∫_{u1}^1 Λ_n(s) ds/s` gives
  **`Theta(C7) ≤ θ exp(−∫_{u1}^{3/5} x_β(s) ds/s) < θ`** for every `β>0` (since `x_β(s)>0`
  on the interval; `β=0` gives only θ). `β>0` automatically excludes code-supported uniform
  minimizers (`Δ=0, I_q>0`), so no separate non-crystallinity clause is needed.
- **Quantifiers are exactly**: one constant `β` uniform in `n` and in `s∈[u1,3/5]`, and the
  inequality must hold for **all global minimizers** at each `(n,s)`. A `β` depending on `n`
  or `s` or only KKT points does not feed this integral bound as stated (KKT is a stronger
  pointwise hypothesis which would imply it only if the same β holds for all KKT points).
- **Not a proof**: no `β>0` is known to satisfy the hypothesis. Conditional bounds only.
  My independent brentq+quad recomputation: `β=1/8` → `3.309366448315`; `1/16` →
  `3.314147018077`; `1/32` → `3.316136062635`; `.05` → `3.314981020670`; `.005` →
  `3.317483747025`; `.001` → `3.317636996962`; all `<θ=3.317667207394`. Pod E w1/w5
  rigorous interval integration gives slightly weaker upper bounds still `<θ`
  (1/16 `3.3141480544`, 1/32 `3.3161364819`, .05 `3.3149817923`, .005 `3.3174837906`,
  .09 `3.3121615592`, .081732 `3.3127793430`). `Δ≤F_s` checked at exact n=1,2,3 points.

### S7-02/S7-03 — Linear hit-property codes and uniform-code class (VALID EXACT)

Let `K≤F7^n` linear, `dim k`, with every nonzero codeword having some coordinate in `{3,4}`
(the zero-mode frequencies). Then **`n≥3k`** (`k/n≤1/3`): over `F7`,
`P(m)=∏_{j=1}^n((m·g_j)^2−9)` has degree `2n`, `P(0)=(−9)^n≠0`, and vanishes on `F7^k\{0}`;
Alon–Füredi (nonvanishing at one point of the grid needs degree `≥k(q−1)=6k`) gives
`2n≥6k`. Direct sums of `K0=span(1,2,3)` in `F7^3` attain `n=3k`. I independently verified
direct sums `k=1..5`: every nonzero message hits `{3,4}`, `P` zero on all nonzero and
`P(0)=6` or `1 mod7`, degrees `2n=6k`.

For `p` uniform on `H=K^⊥` (`|H|=7^{n−k}`), at `u1`: `p∈ker R_n∩Δ`, so `W^{⊗n}p=θ^{−n}1`,
`p` is a global minimizer, `nΔ=(n−k)ln7−nlnθ`, `I_q=n(Λln u1+lnθ)`. With `k/n≤1/3`,
`I_q≤nlnθ`:
```
R = nΔ/I_q ≥ [(2/3)ln7 − lnθ]/lnθ = 0.081726557091927 > 1/16 = 0.0625.
```
Direct sums give `R=0.093411091947`. Hence **TRMI(1/16) is PROVED for all u1
uniform-code global minimizers** (and any `β≤0.081726557`), while `TRMI(1/8)` fails there
(`.093411<.125`, phase-6). **Higher-rate linear `K` cannot drive ratio→0**: rate would need
`ρ*=1−lnθ/ln7=.383701>1/3`, impossible. Exhaustive RREF n=3/4 (w1) and n=3,4 hitting-code
enumeration (w3) agree: n3 only k=1 (8 codes, R=.093411), n4 only k=1 (128), no k=2/k=3.
**Scope caveat:** this is only the u1 uniform-code linear subclass; general nonuniform u1
face and all `s>u1` global minimizers are open; cannot refute weak TRMI(β) for
`β≤0.081726557` and no ratio→0 here.

### S7-04/S7-05 — Sufficient entropy gap and open weak-TRMI status

- For any global minimizer on the window: `L=−ln m`, `H=H(p)`, `R=(H−L)/I_q`. Proved:
  `m≥Σp_x² ⇒ H(p)≥H_2(p)≥L`; KKT/Karamata `Wp≥m1`, `W_xx=1`, `W_xy≥0 ⇒ p_x≤m`;
  `I_q=nΛlns+L≤L`; `I_q≤H`; `m_n(s)≥θ^{−n} ⇒ L≤nlnθ`. Hence
  **`R ≥ H/L − 1`**, and `H(p)≥(1+β)L` (target `β=1/16`: `H≥(17/16)L`, equivalently
  `p_max≤m^{17/16}`) ⇒ `R≥β`.
  Also `H≥(2/3)nln7` ⇒ `Δ≥(2/3)ln7−lnθ=.098011545123484` and `β0=delta0/lnθ=.081726557>1/16`.
  **All unproved all-n**; verified numerically on all listed window candidates
  (p* `H/L−1=.13718`, H floor margin; S62/S65 pass; p_H KKT s=.56–.6 H=ln49; equality at u1
  hyperplane; **fails outside-window n2 crystals s=.7/.8** `H` floor margin −.1128/−.1270,
  so any proof must use the window).
- **Weak-TRMI status:** no positive uniform β proved for all global minimizers; no
  counterexample to all β>0. Upper cap `β≤.093411091947` from u1 hyperplane. Candidate
  `1/16,.05,1/32,.005,.09,.081732` are below the cap and above all other known window ratios;
  not contradicted. u1 face random samples: n2 60 points min `R=.58015`, n3 40/58 points min
  `.70048`; n4 3923 products min `.14787`; no face point with `H<(2/3)nln7`, `Δ<δ0`, or
  `R<.093411`. p_H exact boundary KKT at s=.56–.6: `R=.095906,.100961,.106154,.111483,
  .116945` (>1/16); not global at s>.6 (m_H=.02922449 > global .02843799 at .6). No
  certified-global ratio<.093411; no ratio→0. Global optimality p*/n2 s<1/n3 open.
- **Pod S root completeness:** root `PHASE7_RESULTS.md/json` not present at cutoff 15:47:32;
  lead `PHASE7_STATUS_NOTES.md`, lead constants, worker w1–w5 outputs and w5 audit present.
  w5 audit PASS; only discrepancy is lead arithmetic typo `~0.08196` → correct
  `0.081726557091927` (still >1/16; flagged by w1/w3/w5 and corrected in notes). Lead notes
  also contain `n*0.098223` instead of `n*0.0980115` in item B (inequality/value
  `.081726557` correct). No overclaim; TRMI(1/16) correctly scoped to u1 uniform-code class;
  general weak TRMI and conditional integration labelled open/conditional.

### H3 / Pod A
- **H3 follow-up (S7-08, PRIOR/OPEN):** no new H3 proof/upper/closure in Pod S phase7. Phase-6
  results stand: universal `C` open; no upper `C`; rigorous lower bounds `C≥1.44439340876`
  (Paley13 exact rational dual, alphas/theta exact), `C≥1.30451879097` (w4 exact `rho2(Q)`
  cert) `>θ(Q)/4`, `C≥1.272187` (w1), `C≥1.25` exact C5; Paley37 `~2.290852` numerical only.
  With `C≥1.304518791`, H3 no longer gives `F2(Q)<θ` (`4C≥5.218075>θQ`). No finite-only Theta.
- **Pod A phase7 absent (S7-09):** no `runs/phase7/pod_a_algebraic/`; no new G_p/top-k/
  fractional Haemers claims. Phase-6 status unchanged: top-k product conjecture unproved/no
  counterexample; partial rank-7 d=2 theorem; `G_p(C7)≥B(p)` for `p≥p*=.12381820485186`,
  `p<p*` open; no subtheta representation; no fractional Haemers upper.

### Verdict table

| id | object | verdict |
|---|---|---|
| S7-01 | weak-TRMI uniform β>0 ⇒ Theta<θ; integration formula | **VALID CONDITIONAL THEOREM**; hypothesis unproved; bounds conditional only |
| S7-02 | linear hit-property code rate≤1/3; cannot drive ratio→0 | **VALID PROVED THEOREM** (Alon–Füredi); direct sums tight; R≥.081726557 |
| S7-03 | TRMI(1/16) on u1 uniform-code global minimizers | **VALID PROVED PARTIAL RESULT** (subclass only; not general; not Theta bound) |
| S7-04 | R≥H/L−1; H≥(17/16)L / H≥(2/3)nln7 sufficient | **VALID REDUCTIONS + CONDITIONAL SUFFICIENT LEMMA**; entropy floor unproved; passes window candidates, fails crystals |
| S7-05 | weak-TRMI constant status | **OPEN / honest negative**: no positive uniform β proved; no counterexample all β>0; cap≤.0934110919; candidates not contradicted |
| S7-06 | u1 face / s>u1 KKT searches | **VALID FINITE LAB / negative search**; no ratio<.093411; samples not proof |
| S7-07 | Pod S docs/root/overclaim audit | **VALID DOC AUDIT**: properly scoped; minor arithmetic typos corrected; root absent at cutoff |
| S7-08 | H3 follow-up | **PRIOR/OPEN**: no phase7 H3 advance; phase6 rigorous lower C bounds stand; no upper C |
| S7-09 | Pod A phase7 | **PRIOR/ABSENT**: no Pod A directory; no new G_p/upper claims |
| ALL7-01 | FINAL | **OPEN / no complete proof; weak-TRMI(β>0) unproved generally; partial β=1/16 only uniform-code u1; no unconditional Theta bound** |

## 1. Independent receipts

| check | result | artifact |
|---|---|---|
| Weak-TRMI reduction roots/integrals/conditional bounds | PASS conditional: β=1/8 `3.309366448315`; 1/16 `3.314147018077`; 1/32 `3.316136062635`; .05 `3.314981020670`; .005 `3.317483747025`; .001 `3.317636996962`; all<θ. Δ≤F_s at n1/n2/p* true (margins .2506/.2683/.2465). delta0=.098011545123484; β0=.081726557091927; hyperplane R=.093411091947 | `outputs/audit_weak_trmi.out` |
| Hit-property direct sums / polynomial degree | PASS: k=1..5 (n=3k) every nonzero message hits {3,4}; P zero on nonzero, P(0)=6 or1 mod7; deg2n=6k; rate≤1/3; ratio lower .081726557>1/16; no ratio0 | `outputs/audit_hitting_codes.out` |

## 2. Audit conclusions
1. The conditional implication is correct in direction and constants; it needs
   **uniform beta, all n, all s closed window, all global minimizers**, and strict positivity;
   `β>0` automatically gives strict `<θ`. It does not prove anything without a uniform β.
2. Endpoint counterexample caps any true uniform β at `.093411091947`; it does not kill all
   β>0. No lower counterexample family drives ratio→0; linear u1 uniform codes are capped by
   rate≤1/3 and R≥.081726557; nonlinear face samples and known s>u1 candidates pass 1/16.
3. The Alon–Füredi degree proof and exhaustive n=3/4 RREF checks are exact; the only current
   positive weak-TRMI result is the partial uniform-code u1 subclass at β=1/16.
4. Candidate sufficient entropy gap `H≥(17/16)L` / `H≥(2/3)nln7` is unproved but clean;
   outside-window crystals fail it, so window-specific structure is essential.
5. Minor lead arithmetic typos (`~.08196`, `n*.098223`) are display/transcription only;
   corrected values `.081726557091927` and `.098011545123484` are used everywhere and still
   give the claimed inequalities. No overclaim found in lead/worker docs; Pod S root absent
   at audit cutoff. Pod A absent. H3 unchanged; corridor unchanged; no finite-only Theta claim.

## 3. Coverage
Polled phase7 dirs 15:39–15:48 EST. Pod S lead notes/constants, w1–w5 outputs (code search,
beta proof, global/face search, KKT beta, w5 audit) read; root PHASE7_RESULTS absent at
15:47:32. Pod E PHASE7_RESULTS read for corroboration. Pod A directory absent. Anything later
not audited.
