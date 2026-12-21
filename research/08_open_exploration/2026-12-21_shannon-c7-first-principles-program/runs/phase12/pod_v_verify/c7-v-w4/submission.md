# c7-v-w4 — Phase-12 independent audit: rational interval B&B, Gibbs variational dual, Fourier-width wildcard, Pod A root

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-108`
**Window:** 2026-12-21 16:49–16:56 EST. Write scope: `runs/phase12/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 9 candidates (`A12-01..A12-08`, `ALL12-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Pod A phase-12 material; no finite exact n=2 global certificate, no entropy-gap proof, no certified counterexample.** Corridor unchanged: `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954`; no unconditional Θ bound.

### MAJOR AUDIT FINDING — reported B&B “certified global LB = 1/16” is INVALID (A12-04)
w2’s rational box B&B at 60 nodes reports `.0625=1/16` as `certified_global_LB` with gaps `.028663/.029765/.030757`, and w5’s audit + root §0/§3 repeat it as a validated lower bound. **It is not a valid global lower bound.** The code sets `certified = max(lb ever seen among generated boxes)`, whereas for an incomplete tree the valid global LB is **min over open leaves**. I reproduced w2’s exact algorithm at 60 nodes (`scripts/audit_w2_bnb_probe.py` is a copy of w2 script with diagnostics only):

| s | nodes | open_boxes | min_open_heap_LB | max_seen | reported certified |
|---|---:|---:|---:|---:|---:|
| .56 | 60 | 12 | **0.0** | .0625 | .0625 |
| .58 | 60 | 12 | **0.0** | .0625 | .0625 |
| .60 | 60 | 12 | **0.0** | .0625 | .0625 |

Open boxes have LB 0; the tree has not raised the global lower bound above the initial root LB 0. **True rigorous B&B LB = 0**, not 1/16; reported `.0625` and gaps `.02866/.02977/.03076` must be retracted/corrected in w2 JSON/README, w5 verification/README, and root PHASE12_RESULTS. w5’s statement “reported LB 1/16 valid … certified update can only understate not overstate” is false and was missed. The overall conclusion **“no finite certificate / naive monotone box B&B too weak” remains true and is even stronger**. The separate Phase-11 w5 exact rational all-window lower bound `m2(s)≥.0908519569864053` is valid (A12-05) but does not come from this B&B.

### Rational B&B method itself — valid exact relaxation (A12-03)
For rational box `[l,u]`, `A=W_s⊗W_s` entrywise ≥0, `p=l+d`, `0≤d≤w=u−l`, `Σd=R=1−Σl`:
`q(p)=lᵀAl+2dᵀAl+dᵀAd ≥ lᵀAl+2 min_{0≤d≤w,Σd=R}(Al)ᵀd`; the inner min is an exact rational fractional knapsack (sort rational costs `(Al)_i`, fill capacities); midpoint splits cover the box; pruning `lb≥mstar` is valid. All Fraction arithmetic, no rounding. Only the aggregation/reporting of a global LB is wrong. 60-node budget leaves 12 open boxes and no certificate.

### Gibbs variational dual with local potentials — wrong direction for lower floor (A12-01, VALID NEGATIVE)
`D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f) ≥ H(p)`; hence `U_min(f)=logZ_f+min_{p∈P_n}E_p[f]` is an **upper bound** on `min H(p)`. If `U_min<ln49` it would exhibit a counterexample (`H(p)≤D_f(p)<ln49`); `U_min≥ln49` gives **no lower certificate**. w1 n3 best D: ti1 `4.582913354`, ti2 `4.710718805`, ti12 `4.622709863`, full12 `4.573196464` — all > `ln49=3.891820298`; at `p_H` every local class gives `D=ln343=5.837730447` (`f=0` optimal, gap `ln7`). n2 sanity > floor. Full12 tight on sparse p2/p2⊗p1, not on p_H; no `D<ln49`, no counterexample, no lower certificate. Local Gibbs route dead for proving the floor.

### Fourier-width wildcard REFUTED at n=3 (A12-02, numerical witness wide margin)
Saved LP vertex p (support125, sum≈1, min0, constraint residual `5.3e-12`) recomputed from the actual vector (`audit_fourier_width.out`): `S2=.01329090407`, **`R=Σ_h c(h)²/(49S2²)=.37220079224<1`**, `H2(q)=ln(7/R)=2.9342319553>ln7=1.9459101491`, `H2(p)=4.320675382>(2/3)·3ln7=3.891820298`, `H2(p)+H2(q)=7.254907337≥ln343=5.837730447`; `S2<1/49=.020408163`, so the **collision/entropy floor still holds on the witness**. R≥1 ⇔ H2(q)≤ln7 at n=3; R<1 refutes the sufficient Fourier-width condition. 120/120 random LP vertices R∈[.3722,.4973]<1; 56 hyperplane cosets R=1 equality; uniform R=7; mixtures ≥4.93. Current saved vector gives `.3722`, not w3’s earlier stale `.4246`; root notes discrepancy and uses recomputation; w3 README/notes contain stale `.4246/2.8025` and one “no counterexample” note inconsistent with vector. Route dead; collision bound untouched/open. (Float LP witness, not exact algebraic vertex, but margin `.628` from 1 and residual 5e-12 is robust.)

### n=2 global / entropy status
- **n=2 global OPEN (A12-05):** exact KKT candidates at .56/.58/.60 are feasible upper bounds/local strict minima; K1 gaps `8.26e-5/3.11e-4/4.92e-4` (K1 exact rational only at .60 prior; .56/.58 numeric); phase11 w5 rigorous rational LB `m2(s)≥.0908519569864053` all window is valid separately; B&B gives no improvement; no global cert; no counterexample.
- **Entropy gap OPEN (A12-06):** no proof any positive c/β or `H≥(17/16)L_n`; no certified counterexample. CE uniform positivity already refuted Phase11; Gibbs dual only upper bounds; Fourier-width refuted. Actual gaps positive known candidates.
- **Corridor unchanged; no new Θ; H3/closure unchanged.**

### Root/docs/overclaim (A12-07)
Root PHASE12_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS present by16:54. Root correctly flags Gibbs direction, w3 stale numbers (uses `.3722/2.9342`), honestly says no finite n2/entropy certificate/no Θ. **But it repeats the invalid certified global LB 1/16 and gaps .0287**; w2 README/JSON and w5 `bound_validity` also assert it. w2 README table `open_boxes61` vs JSON12 stale (w5 noted). w3 README/notes stale. No material overclaim on Gibbs direction/no-cert/no-Θ; LB1/16 must be retracted; no-cert conclusion stands stronger.

### Verdict table
| id | object | verdict |
|---|---|---|
| A12-01 | Gibbs variational local dual | **VALID NEGATIVE/logical obstruction**: upper bounds on min H; cannot certify floor; no witness |
| A12-02 | Fourier-width wildcard n=3 | **VALID (numerical, wide margin) REFUTATION**; collision floor holds on witness; w3 stale numbers flagged |
| A12-03 | rational box relaxation/method | **VALID EXACT RATIONAL METHOD**; Fraction knapsack LB/cover/prune; no cert in budget |
| A12-04 | reported certified global LB 1/16 | **OVERCLAIM / INVALID**: max seen≠min open; true B&B LB0; w2/w5/root retract |
| A12-05 | n=2 global status | **PRIOR/OPEN**: no cert; K1 gaps; phase11 rational LB valid separately; no counterexample |
| A12-06 | entropy-gap status | **OPEN / honest negative**: no proof/no certified counterexample; Gibbs/Fourier routes insufficient |
| A12-07 | Pod A root/docs/overclaim | **VALID DOC AUDIT with OVERCLAIM flag**: LB1/16 invalid; w3/open-box stale notes; otherwise honest |
| A12-08 | Pod A overall | **OPEN / HONEST NEGATIVE** with LB overclaim; no complete proof/Θ |
| ALL12-01 | FINAL | **OPEN / NO COMPLETE PROOF; B&B LB1/16 invalid; no finite cert; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| Fourier-width witness recompute | PASS: support125, S2 `.01329090407`, R `.37220079224<1`, H2(q) `2.934231955>ln7`, H2(p) `4.320675382`, sum `7.254907337≥ln343`, S2 `<1/49` | `outputs/audit_fourier_width.out` |
| B&B global LB aggregation | FAIL/OVERCLAIM: exact repro of 60-node w2 run: open_boxes12, min_open_heap_LB `0.0`, max_seen `.0625`, reported `.0625` for all three s. True valid global LB = min open = `0.0` | `outputs/w2_bnb_probe.json`, `outputs/w2_bnb_probe.log` |

## 2. Audit conclusions
1. **No complete proof or finite exact n=2 certificate** from this phase; B&B tree far from closing (actually no global LB improvement).
2. **Reported B&B global LB 1/16 is invalid**—max seen among generated boxes, not min over open leaves. Correct root/w2/w5 claims; separate phase11 rational lower bound stands.
3. Gibbs local dual direction correctly diagnosed as upper-bound-only; cannot prove floor. Fourier-width sufficient condition genuinely refuted by wide-margin numerical witness; collision bound unaffected.
4. Stale documentation: w3 `.4246/2.8025` vs saved vector `.3722/2.9342`; w2 `open_boxes61` vs12; w5 missed LB aggregation bug. Root mostly honest; LB retraction required. No Θ bound; corridor/H3 unchanged.

## 3. Coverage
Polled phase12 dirs 16:49–16:56 EST. Pod A root PHASE12_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/STATUS, lead, w1–w5 outputs/READMEs/scripts read; w2 B&B reproduced from its exact script; w3 witness recomputed from saved vector. Anything later not audited.
